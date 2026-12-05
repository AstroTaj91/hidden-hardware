"""Backward integration of SBDB orbits and their covariance clones with REBOUND (IAS15).

Full N-body: Sun, Mercury, Venus, Earth, Moon, Mars, Jupiter, Saturn, Uranus, Neptune (system
barycentres for the outer planets), started from JPL DE421 states at the orbit epoch (skyfield-data copy
of de421.bsp, read with jplephem). No asteroid perturbers, no relativity (stated limits for T2-lite).
ASSIST was tried first and could not read DE421 here (it returned inf states), so it is not used.
Elements from SBDB are heliocentric ecliptic J2000, TDB.
"""
import json, math, os, urllib.parse, urllib.request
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

# IAS15 step floor (days). A clone that dives through or near Earth's centre (point mass, plus J2 in ASSIST)
# would otherwise shrink the step without limit and hang the run. 1e-4 d = 8.6 s; at 10 km/s that is 86 km
# per step, negligible against the 75,000 km departure test (PROTOCOL A5 note).
MIN_DT = 1e-4


def _set_min_dt(sim):
    """Set the IAS15 step floor on REBOUND 4.x (sim.ri_ias15) or 5.x (sim.integrator fields)."""
    try:
        sim.ri_ias15.min_dt = MIN_DT
    except AttributeError:
        sim.integrator.min_dt = MIN_DT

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


class BudgetExceeded(RuntimeError):
    """A wall-clock budget ran out inside an ASSIST pass (PROTOCOL A6)."""


# A6: all particles of a group share one IAS15 step, so one clone caught in a tight geocentric orbit drags the whole
# group down to the MIN_DT floor for decades of simulated time. A group that overruns its budget is re-run one particle
# at a time; a particle that overruns its own budget gets NaN distances (= not recovered) and is counted as a timeout.
GROUP_BUDGET_S = float(os.environ.get("HH_GROUP_BUDGET_S", "900"))
CLONE_BUDGET_S = float(os.environ.get("HH_CLONE_BUDGET_S", "60"))


def _integrate_budgeted(ep, states, grid, betas=None):
    try:
        return _integrate_assist(ep, states, grid, betas, budget=GROUP_BUDGET_S)
    except BudgetExceeded:
        print(f"[A6] group of {len(states)} over {GROUP_BUDGET_S:.0f}s: re-running one particle at a time", flush=True)
    T = np.array(grid, dtype=float)
    D = np.full((len(grid), len(states)), np.nan)
    V = np.full((len(grid), len(states)), np.nan)
    n_to = 0
    for k, st in enumerate(states):
        try:
            _, d, v = _integrate_assist(ep, [st], grid, None if betas is None else [betas[k]], budget=CLONE_BUDGET_S)
            D[:, k], V[:, k] = d[:, 0], v[:, 0]
        except BudgetExceeded:
            n_to += 1
    print(f"[A6] {n_to} of {len(states)} particles timed out (counted as not recovered)", flush=True)
    return T, D, V


def _integrate(ep, states, grid, betas=None):
    """One monotonic pass (forward or backward) over the sample times in grid."""
    if backend() == "assist":
        return _integrate_budgeted(ep, states, grid, betas)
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
    _set_min_dt(sim)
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


# ---------------------------------------------------------------------------------------------------------
# Optional backend: ASSIST (ephemeris-driven, JPL DE440 + sb441-n16), selected with HH_BACKEND=assist.
# Default (HH_BACKEND unset or "nbody") is the N-body code above, unchanged.
#   HH_EPH_PLANETS   path of the planets file (linux_p1550p2650.440)
#   HH_EPH_ASTEROIDS path of the asteroid file (sb441-n16.bsp)
# ASSIST works in barycentric ICRF, au and days, with time = JD - ephem.jd_ref; planets, Moon and the 16
# asteroids come from the ephemeris (the simulation holds only test particles). API verified against the
# installed assist 1.2.3 python sources (assist/ephem.py, assist/extras.py): Ephem(planets, asteroids),
# Ephem.jd_ref, Ephem.get_particle(name, t), Extras(sim, ephem), Extras.forces (list of upper-case names),
# Extras.alpha/nk/nm/nn/r0 (plain fields), Extras.particle_params (flat float64 array, A1,A2,A3 per particle),
# Extras.integrate_or_interpolate(t).
import os

_ephem = None
SUN_GM_AU = BODIES[0][1] * GM_UNIT            # au^3/day^2
_ASSIST_FORCES = ["SUN", "PLANETS", "ASTEROIDS", "EARTH_HARMONICS", "SUN_HARMONICS", "GR_EIH"]


def backend():
    return os.environ.get("HH_BACKEND", "nbody").strip().lower()


def reset_ephem():
    """Drop the cached ASSIST ephemeris (call in forked workers)."""
    global _ephem
    _ephem = None


def assist_ephem():
    global _ephem
    if _ephem is None:
        import assist
        _ephem = assist.Ephem(os.environ["HH_EPH_PLANETS"], os.environ["HH_EPH_ASTEROIDS"])
    return _ephem


def _pvec(p):
    return np.array([p.x, p.y, p.z]), np.array([p.vx, p.vy, p.vz])


def earth_sun_state(jd):
    """((Earth r, v), (Sun r, v)): barycentric ICRF, au and au/day, from the ACTIVE backend's ephemeris."""
    if backend() == "assist":
        eph = assist_ephem(); t = jd - eph.jd_ref
        return _pvec(eph.get_particle("Earth", t)), _pvec(eph.get_particle("Sun", t))
    return body_state("Earth", jd), body_state("Sun", jd)


def _assist_sim(ep, states, betas):
    """REBOUND simulation + ASSIST extras holding test particles (heliocentric equatorial states at ep)."""
    import assist
    eph = assist_ephem()
    sim = rebound.Simulation()
    sim.t = ep - eph.jd_ref
    sr, sv = _pvec(eph.get_particle("Sun", sim.t))
    for r, v in states:
        sim.add(x=r[0] + sr[0], y=r[1] + sr[1], z=r[2] + sr[2], vx=v[0] + sv[0], vy=v[1] + sv[1], vz=v[2] + sv[2])
    ex = assist.Extras(sim, eph)
    forces = list(_ASSIST_FORCES)
    if betas is not None:
        # sunlight pressure: radial acceleration beta*GM_sun/r^2. ASSIST's non-grav model is
        # a = (A1 rhat + A2 that + A3 nhat) * g(r), g(r) = alpha (r/r0)^-nm (1+(r/r0)^nn)^-nk; with alpha=1,
        # nk=0, nm=2, nn=0, r0=1 au, g = 1/r^2, so A1 = beta*GM_sun/(1 au)^2 (au = 1 here), A2 = A3 = 0.
        forces.append("NON_GRAVITATIONAL")
        ex.forces = forces
        ex.alpha, ex.nk, ex.nm, ex.nn, ex.r0 = 1.0, 0.0, 2.0, 0.0, 1.0
        ex.particle_params = np.array([[b * SUN_GM_AU, 0.0, 0.0] for b in betas], dtype=np.float64).ravel()
    else:
        ex.forces = forces
    return sim, ex, eph


def _check_status(sim, where):
    """libassist's assist_integrate_or_interpolate only PRINTS 'Error: simulation exited with status ...' /
    'cannot interpolate ...' and leaves the previous state in sim.particles; the REBOUND exit status is the only
    machine-readable signal (C field `status`, python ctypes field `_status`; `sim.status` is a printing method).
    REBOUND convention: <= 0 running / paused / success, > 0 an error exit."""
    st = sim._status
    if st > 0:
        raise RuntimeError(f"ASSIST integration failed at {where}: REBOUND exit status {st}")


def _integrate_assist(ep, states, grid, betas=None, budget=None):
    """ASSIST version of _integrate: same arguments and return values (T, D, V = geocentric distance, speed).
    budget: wall-clock seconds; raises BudgetExceeded when it runs out (checked at every sample time)."""
    import time as _time
    t_start = _time.monotonic()
    if betas is not None and len(betas) != len(states):
        raise ValueError("betas must have one entry per state")
    sim, ex, eph = _assist_sim(ep, states, betas)
    sim.dt = -0.1 if grid[0] < ep else 0.1
    _set_min_dt(sim)
    T, D, V = [], [], []
    for tj in grid:
        ex.integrate_or_interpolate(tj - eph.jd_ref)
        _check_status(sim, f"t={tj}")
        if budget is not None and _time.monotonic() - t_start > budget:
            raise BudgetExceeded(f"t={tj}")
        er, ev = _pvec(eph.get_particle("Earth", tj - eph.jd_ref))
        P = np.array([[p.x, p.y, p.z] for p in sim.particles]) - er
        Vv = np.array([[p.vx, p.vy, p.vz] for p in sim.particles]) - ev
        T.append(tj)
        D.append(np.linalg.norm(P, axis=1))
        V.append(np.linalg.norm(Vv, axis=1))
    return np.array(T), np.array(D), np.array(V)


def final_states(ep, states, t_end, betas=None):
    """ASSIST only: integrate heliocentric equatorial states from ep to t_end (either direction) and return them
    as heliocentric equatorial (r, v) at t_end, relative to the ephemeris Sun at t_end."""
    if backend() != "assist":
        raise RuntimeError("final_states needs HH_BACKEND=assist")
    sim, ex, eph = _assist_sim(ep, states, betas)
    sim.dt = -0.1 if t_end < ep else 0.1
    _set_min_dt(sim)
    t = t_end - eph.jd_ref
    ex.integrate_or_interpolate(t)
    _check_status(sim, f"t={t_end}")
    sr, sv = _pvec(eph.get_particle("Sun", t))
    return [(_pvec(p)[0] - sr, _pvec(p)[1] - sv) for p in sim.particles]
