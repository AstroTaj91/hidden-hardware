"""Backward integration of SBDB orbits and their covariance clones with REBOUND (IAS15).

Full N-body: Sun, Mercury, Venus, Earth, Moon, Mars, Jupiter, Saturn, Uranus, Neptune (system
barycentres for the outer planets), started from JPL DE421 states at the orbit epoch (skyfield-data copy
of de421.bsp, read with jplephem). No asteroid perturbers, no relativity (stated limits for T2-lite).
ASSIST was tried first and could not read DE421 here (it returned inf states), so it is not used.
Elements from SBDB are heliocentric ecliptic J2000, TDB.
"""
import json, math, urllib.parse, urllib.request
from pathlib import Path

import numpy as np
import rebound
from jplephem.spk import SPK

ROOT = Path(__file__).resolve().parents[1]
EPH = Path("/home/claude/eph/de421.bsp")
K = 0.01720209895            # Gaussian constant, au^1.5/day
GM = K * K                   # Sun GM, au^3/day^2
EPS = math.radians(84381.448 / 3600.0)   # J2000 obliquity
AU_KM = 149597870.7
R_EARTH_AU = 6378.137 / AU_KM

_spk = None
# GM in km^3/s^2 (DE421 values); bodies as (name, SPK chain from SSB)
BODIES = [("Sun", 132712440040.944, [(0, 10)]),
          ("Mercury", 22032.09, [(0, 1)]),
          ("Venus", 324858.592, [(0, 2)]),
          ("Earth", 398600.436, [(0, 3), (3, 399)]),
          ("Moon", 4902.800, [(0, 3), (3, 301)]),
          ("Mars", 42828.376, [(0, 4)]),
          ("Jupiter", 126712764.8, [(0, 5)]),
          ("Saturn", 37940585.2, [(0, 6)]),
          ("Uranus", 5794548.6, [(0, 7)]),
          ("Neptune", 6836535.0, [(0, 8)])]
GM_UNIT = 86400.0 ** 2 / AU_KM ** 3


def spk():
    global _spk
    if _spk is None:
        _spk = SPK.open(str(EPH))
    return _spk


def body_state(name, jd):
    """Barycentric ICRF state (au, au/day) of a body at JD TDB."""
    chain = next(b[2] for b in BODIES if b[0] == name)
    r = np.zeros(3); v = np.zeros(3)
    for c, t in chain:
        p, vel = spk()[c, t].compute_and_differentiate(jd)
        r += p; v += vel
    return r / AU_KM, v / AU_KM


def sbdb(des, cache=True):
    p = ROOT / "data/raw" / f"sbdb_{des.replace(' ', '')}.json"
    if cache and p.exists():
        d = json.loads(p.read_text())
        if "orbit" in d and "covariance" in d["orbit"]:
            return d
    q = urllib.parse.urlencode({"sstr": des, "cov": "mat", "full-prec": "1"})
    d = json.load(urllib.request.urlopen("https://ssd-api.jpl.nasa.gov/sbdb.api?" + q, timeout=60))
    p.write_text(json.dumps(d))
    return d


def kep_to_cart(a, e, i, om, w, M):
    """Heliocentric ecliptic elements (angles rad) -> position, velocity (au, au/day)."""
    E = M
    for _ in range(50):
        dE = (E - e * math.sin(E) - M) / (1 - e * math.cos(E))
        E -= dE
        if abs(dE) < 1e-14:
            break
    cE, sE = math.cos(E), math.sin(E)
    b = a * math.sqrt(1 - e * e)
    xp, yp = a * (cE - e), b * sE
    n = math.sqrt(GM / a ** 3)
    r = a * (1 - e * cE)
    vxp, vyp = -a * n * sE * a / r, b * n * cE * a / r
    co, so, ci, si, cw, sw = math.cos(om), math.sin(om), math.cos(i), math.sin(i), math.cos(w), math.sin(w)
    R = np.array([[co * cw - so * sw * ci, -co * sw - so * cw * ci],
                  [so * cw + co * sw * ci, -so * sw + co * cw * ci],
                  [sw * si, cw * si]])
    return R @ [xp, yp], R @ [vxp, vyp]


def ecl_to_eq(v):
    c, s = math.cos(EPS), math.sin(EPS)
    return np.array([v[0], c * v[1] - s * v[2], s * v[1] + c * v[2]])


def cov_clones(d, n, seed=1):
    """Nominal + n clones as heliocentric-equatorial states at the covariance epoch (JD TDB).

    Covariance labels from SBDB: e, q, tp, node, peri, i (angles deg, tp JD). Non-grav terms are
    dropped from the sample (T2-lite)."""
    c = d["orbit"]["covariance"]
    lab = c["labels"]
    el = {x["name"]: float(x["value"]) for x in c["elements"]}
    mean = np.array([el[k] for k in ("e", "q", "tp", "om", "w", "i")])
    C = np.array(c["data"], dtype=float)
    idx = [lab.index(k) for k in ("e", "q", "tp", "node", "peri", "i")]
    C = C[np.ix_(idx, idx)]
    rng = np.random.default_rng(seed)
    S = np.vstack([mean, rng.multivariate_normal(mean, C, size=n)]) if n else mean[None]
    ep = float(c["epoch"])
    out = []
    for e, q, tp, om, w, inc in S:
        a = q / (1 - e)
        M = math.sqrt(GM / a ** 3) * (ep - tp)
        r, v = kep_to_cart(a, e, math.radians(inc), math.radians(om), math.radians(w), M)
        out.append((ecl_to_eq(r), ecl_to_eq(v)))
    return ep, out


def run_back(ep, states, t_end_jd, sample_dt=0.05, windows=None, betas=None):
    """Integrate states (heliocentric eq., at epoch ep) back to t_end_jd, and also forward over any part of a
    window that lies after the epoch (so a close approach just after the covariance epoch is not lost).

    Returns times (JD, descending), geocentric distances (au) and speeds (au/day) for every particle, sampled
    every sample_dt days inside the windows [(jd0, jd1), ...] and every 2 days elsewhere."""
    windows = list(windows or [])
    back = []
    t = ep
    while t > t_end_jd:
        inwin = any(w0 - 2 <= t <= w1 + 2 for w0, w1 in windows)
        t = max(t - (sample_dt if inwin else 2.0), t_end_jd)
        back.append(t)
    t_fwd_end = max([w1 for _, w1 in windows if w1 > ep] or [ep])
    fwd = []
    t = ep
    while t < t_fwd_end:
        t = min(t + sample_dt, t_fwd_end)
        fwd.append(t)
    parts = []
    if fwd:
        parts.append(_integrate(ep, states, fwd, betas))
    if back:
        parts.append(_integrate(ep, states, back, betas))
    T = np.concatenate([p[0] for p in parts]); D = np.vstack([p[1] for p in parts]); V = np.vstack([p[2] for p in parts])
    o = np.argsort(-T)
    return T[o], D[o], V[o]


def _integrate(ep, states, grid, betas=None):
    """One monotonic pass (forward or backward) over the sample times in grid."""
    sim = rebound.Simulation()
    sim.integrator = "ias15"
    sim.t = ep
    for name, gm, _ in BODIES:
        r, v = body_state(name, ep)
        sim.add(m=gm * GM_UNIT, x=r[0], y=r[1], z=r[2], vx=v[0], vy=v[1], vz=v[2])
    nb = sim.N
    sim.N_active = nb
    sim.testparticle_type = 0
    sr, sv = body_state("Sun", ep)
    for r, v in states:
        sim.add(x=r[0] + sr[0], y=r[1] + sr[1], z=r[2] + sr[2],
                vx=v[0] + sv[0], vy=v[1] + sv[1], vz=v[2] + sv[2])
    if betas is not None:          # solar radiation pressure on test particles (REBOUNDx)
        import reboundx
        rx = reboundx.Extras(sim)
        rf = rx.load_force("radiation_forces")
        rx.add_force(rf)
        rf.params["c"] = 299792.458 * 86400.0 / AU_KM     # au/day
        sim.particles[0].params["radiation_source"] = 1
        for k, b in enumerate(betas):
            sim.particles[nb + k].params["beta"] = float(b)
    sim.dt = -0.5 if grid[0] < ep else 0.5
    ie = 3   # Earth's index
    rx_ref = rx if betas is not None else None   # keep REBOUNDx alive during the run
    T, D, V = [], [], []
    for tj in grid:
        sim.integrate(tj, exact_finish_time=1)
        ea = sim.particles[ie]
        tp = sim.particles[nb:]
        P = np.array([[p.x - ea.x, p.y - ea.y, p.z - ea.z] for p in tp])
        Vv = np.array([[p.vx - ea.vx, p.vy - ea.vy, p.vz - ea.vz] for p in tp])
        T.append(tj)
        D.append(np.linalg.norm(P, axis=1))
        V.append(np.linalg.norm(Vv, axis=1))
    return np.array(T), np.array(D), np.array(V)
