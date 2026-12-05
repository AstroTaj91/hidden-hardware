"""Envelope test (PROTOCOL A2): how far back can each arc length reach?

Usage: python -m hh.envelope [--n-objects 60] [--clones 100] [--seed 20261205] [--out results/envelope]
                             [--workers 2]

Pipeline (A2, rules unchanged):
 1. draw departures from GCAT (1960-2023, equal numbers per era 1960-79 / 1980-99 / 2000-09 / 2010-23);
 2. synthetic truth: Earth's barycentric state + 0.0001 au offset (A3; A2 had 0.0005) and v_inf ~ U(1,4) km/s along one random
    isotropic direction, beta = 7.69e-6 (sunlight pressure on);
 3. integrate forward to 2026-12-01; discovery epoch = last Earth pass < 0.05 au at least 365 d after departure;
 4. truth state at discovery -> heliocentric ecliptic elements (e, q, tp, node, peri, i);
 5. for each arc class: estimate = truth + one draw from a borrowed SBDB covariance, clones = estimate + draws;
 6. integrate estimate and clones back (gravity only, and again with the true sunlight pressure);
 7. recovered = at least 5 % of clones within 75,000 km of Earth during [departure, departure + 1 d];
 8. cells = arc class x years back x mode, coloured green / amber / red.

A3 amendments implemented: v_inf is the hyperbolic excess speed; offset 0.0001 au; truth and recovery run on the
same backend (HH_BACKEND=assist: ASSIST with DE440 + sb441-n16, see hh/integrate.py; default nbody); control gate:
the run is valid only if the zero-error control is recovered for >= 95 % of surviving objects in each gated mode
(--gate-modes), otherwise cells.json says FAILED and every cell of a failing mode is "uncoloured".

Implementation notes (choices the spec leaves open; all are written into the output files):
 * Time scale: GCAT dates are UTC, treated as TDB (the 69 s difference is ignored, as in T1/T2).
 * The discovery epoch is the refined minimum on a 0.01 d grid anchored at the departure JD, so that the
   back-integration (which samples at 0.01 d steps from the epoch) lands exactly on the departure instant.
 * The truth state at the discovery epoch is re-expressed so that its position and velocity RELATIVE TO EARTH
   are kept, but with Earth and Sun taken from the DE421 ephemeris (integrate.run_back re-initialises all planets
   from DE421 at the epoch, whereas the forward truth run drifts from DE421 by up to ~1,000 km per 20 yr).
 * Draws that give e < 0, e >= 1 or q <= 0 are rejected and re-drawn (counted in objects.csv).
 * A control particle (exact truth elements, no error) rides along in every back-integration; its minimum
   distance on launch day is written to objects.csv as `control_min_dist_km`. It shows the ceiling set by the
   integrator itself, with no orbit error at all.
"""
import argparse, csv, json, math, os, time
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import rebound

from hh import integrate as I
from hh.t1_screen import load_departures, JD_UNIX

ROOT = Path(__file__).resolve().parents[1]
NEO_LIST = ROOT / "data/raw/sbdb_neo_2026-12-05.json"

BETA = 7.69e-6                      # A/m = 0.01 m2/kg
END_JD = 2461375.5                  # 2026-12-01 00:00 (UTC ~ TDB)
OFFSET_AU = 0.0001                 # A3: 14,960 km (A2 had 0.0005 au)
PASS_AU = 0.05
MIN_AFTER_DAYS = 365.0
THRESH_KM = 75000.0
RECOVER_FRAC = 0.05
FINE = 0.01                          # days
TOL = 1e-5                           # days, tolerance on window edges (float accumulation of sample times)
LABELS = ("e", "q", "tp", "node", "peri", "i")
COV_NAMES = ("e", "q", "tp", "om", "w", "i")      # the same six, as named in orbit.covariance.elements
CLASSES = {"days": (3, 10), "month": (20, 45), "year": (300, 800), "multi-year": (2000, 1e9)}
BINS = [(0, 5), (5, 15), (15, 30), (30, 67)]
MODES = ("gravity_only", "with_srp", "srp_fitted")
AM_REL = {"month": 0.30, "year": 0.10, "multi-year": 0.10}      # A8: relative A/m error of a fit; days: unknown
N_DECOYS = 10                                                   # A8: decoy dates per object
DECOY_GAP = 30.0                                                # A8: days kept clear of departure and discovery


# ------------------------------------------------------------------ time helpers

def jd_from_utc(y, mo, d):
    return datetime(y, mo, d, tzinfo=timezone.utc).timestamp() / 86400.0 + JD_UNIX


def utc_iso(jd):
    return datetime.fromtimestamp((jd - JD_UNIX) * 86400.0, tz=timezone.utc).strftime("%Y-%m-%d %H:%M")


ERAS = [("1960-79", jd_from_utc(1960, 1, 1), jd_from_utc(1980, 1, 1)),
        ("1980-99", jd_from_utc(1980, 1, 1), jd_from_utc(2000, 1, 1)),
        ("2000-09", jd_from_utc(2000, 1, 1), jd_from_utc(2010, 1, 1)),
        ("2010-23", jd_from_utc(2010, 1, 1), jd_from_utc(2024, 1, 1))]


# ------------------------------------------------------------------ orbital elements

def eq_to_ecl(v):
    """Inverse of integrate.ecl_to_eq (rotation about x by the J2000 obliquity)."""
    c, s = math.cos(I.EPS), math.sin(I.EPS)
    return np.array([v[0], c * v[1] + s * v[2], -s * v[1] + c * v[2]])


def cart_to_kep(r, v, epoch):
    """Heliocentric ecliptic position/velocity (au, au/day) -> dict(e, q, tp, node, peri, i, a, M).

    Angles in degrees, tp in JD (the perihelion passage nearest the epoch, M in (-180, 180]); two-body with the
    Gaussian constant, the exact inverse of integrate.kep_to_cart. Elliptic orbits only (raises ValueError).
    For i = 0 the node is set to 0 and for e = 0 the perihelion argument is set to 0 (undefined cases)."""
    r = np.asarray(r, float); v = np.asarray(v, float)
    mu = I.GM
    rn = np.linalg.norm(r)
    h = np.cross(r, v); hn = np.linalg.norm(h)
    evec = np.cross(v, h) / mu - r / rn
    e = np.linalg.norm(evec)
    en = mu / rn - np.dot(v, v) / 2.0 * 1.0       # -(specific energy) = mu/(2a)
    if en <= 0:
        raise ValueError("not an elliptic orbit")
    a = mu / (2.0 * en)
    if e >= 1.0:
        raise ValueError("e >= 1")
    i = math.acos(max(-1.0, min(1.0, h[2] / hn)))
    nvec = np.array([-h[1], h[0], 0.0]); nn = np.linalg.norm(nvec)
    if nn < 1e-14 * hn:
        node = 0.0; xhat = np.array([1.0, 0.0, 0.0])
    else:
        node = math.atan2(h[0], -h[1]) % (2 * math.pi); xhat = nvec / nn
    yhat = np.cross(h / hn, xhat)
    if e < 1e-12:
        peri = 0.0; ex, ey = np.dot(r, xhat) / rn, np.dot(r, yhat) / rn     # use r as the reference direction
        nu = math.atan2(ey, ex)
    else:
        peri = math.atan2(np.dot(evec, yhat), np.dot(evec, xhat)) % (2 * math.pi)
        # true anomaly: angle from evec to r in the orbit plane
        ehat = evec / e; phat = np.cross(h / hn, ehat)
        nu = math.atan2(np.dot(r, phat), np.dot(r, ehat))
    E = 2.0 * math.atan2(math.sqrt(1 - e) * math.sin(nu / 2), math.sqrt(1 + e) * math.cos(nu / 2))
    M = E - e * math.sin(E)
    M = (M + math.pi) % (2 * math.pi) - math.pi if abs(M) > math.pi else M
    n = math.sqrt(mu / a ** 3)
    return {"a": a, "e": e, "q": a * (1 - e), "tp": epoch - M / n, "node": math.degrees(node),
            "peri": math.degrees(peri), "i": math.degrees(i), "M": math.degrees(M)}


def elements_to_state(el, epoch):
    """dict(e, q, tp, node, peri, i) -> heliocentric EQUATORIAL (r, v) at epoch, via integrate.kep_to_cart."""
    a = el["q"] / (1 - el["e"])
    M = math.sqrt(I.GM / a ** 3) * (epoch - el["tp"])
    M = (M + math.pi) % (2 * math.pi) - math.pi
    r, v = I.kep_to_cart(a, el["e"], math.radians(el["i"]), math.radians(el["node"]), math.radians(el["peri"]), M)
    return I.ecl_to_eq(r), I.ecl_to_eq(v)


# ------------------------------------------------------------------ synthetic truth

def draw_departures(deps, n_objects, seed):
    """n_objects departures, equal numbers per era (remainder to the earliest eras); seeded."""
    rng = np.random.default_rng(seed)
    per = [n_objects // 4 + (1 if k < n_objects % 4 else 0) for k in range(4)]
    out = []
    for (name, lo, hi), k in zip(ERAS, per):
        pool = [(g, d) for g, d in enumerate(deps) if lo <= d["jd"] < hi]
        pick = rng.choice(len(pool), size=min(k, len(pool)), replace=False)
        out += [dict(pool[j][1], gidx=pool[j][0], era=name) for j in sorted(pick)]
    return out


MU_EARTH = next(b[1] for b in I.BODIES if b[0] == "Earth")      # km^3/s^2


def truth_start(dep_jd, rng, speed_mode="excess"):
    """Heliocentric EQUATORIAL (r, v) of the synthetic object at departure, plus bookkeeping.
    Earth barycentric state + OFFSET_AU along one isotropic random unit vector u; velocity along the same u.
    v_inf ~ U(1,4) km/s is the hyperbolic EXCESS speed (A2): the speed relative to Earth at the offset is
    sqrt(v_inf^2 + 2 mu_E / r0) (speed_mode='excess', default, A3 item 1; always escaping). With
    speed_mode='relative' the speed at the offset is v_inf itself (mostly Earth-bound; kept only for comparison)."""
    u = rng.normal(size=3); u /= np.linalg.norm(u)
    vinf = rng.uniform(1.0, 4.0)
    r0 = OFFSET_AU * I.AU_KM
    vrel = math.sqrt(vinf ** 2 + 2.0 * MU_EARTH / r0) if speed_mode == "excess" else vinf
    (er, ev), (sr, sv) = I.earth_sun_state(dep_jd)      # from the active backend's ephemeris
    r = er + OFFSET_AU * u - sr
    v = ev + vrel * 86400.0 / I.AU_KM * u - sv
    return {"state": (r, v), "vinf_kms": vinf, "vrel_kms": vrel, "u": u}


@contextmanager
def _capture_sims():
    """Hand back the REBOUND simulation(s) that integrate._integrate builds, so the final particle states can
    be read (_integrate itself returns only distances). integrate.py is not modified."""
    made = []

    def factory(*a, **k):
        s = rebound.Simulation(*a, **k); made.append(s); return s

    old = I.rebound
    I.rebound = SimpleNamespace(Simulation=factory)
    try:
        yield made
    finally:
        I.rebound = old


_NAMES = [b[0] for b in I.BODIES]


def forward_state(dep_jd, state, beta, ep):
    """Integrate one test particle forward from dep_jd to ep (via integrate._integrate) and return its
    heliocentric equatorial state at ep. ASSIST backend: straight from the ephemeris-driven integration (truth
    and recovery share one ephemeris, nothing to re-express). N-body backend: re-expressed against DE421
    Earth/Sun (see module docstring)."""
    if I.backend() == "assist":
        return I.final_states(dep_jd, [state], ep, [beta] if beta is not None else None)[0]
    with _capture_sims() as made:
        I._integrate(dep_jd, [state], [ep], [beta] if beta is not None else None)
        sim = made[-1]
        nb = len(_NAMES)
        P = sim.particles
        rp = np.array([P[nb].x, P[nb].y, P[nb].z]); vp = np.array([P[nb].vx, P[nb].vy, P[nb].vz])
        ie = _NAMES.index("Earth")
        re_ = np.array([P[ie].x, P[ie].y, P[ie].z]); ve = np.array([P[ie].vx, P[ie].vy, P[ie].vz])
    er, ev = I.body_state("Earth", ep)
    sr, sv = I.body_state("Sun", ep)
    return (er + (rp - re_) - sr, ev + (vp - ve) - sv)


def find_discovery(dep_jd, state, beta=BETA, end_jd=END_JD):
    """Last Earth pass < PASS_AU at least MIN_AFTER_DAYS after dep_jd. Returns (ep_jd, min_dist_au) or None.

    Pass 1: 2-day samples (integrate._integrate); a sample is a candidate local minimum if it is <= both
    neighbours and could hide a true minimum under PASS_AU (its distance minus one day of geocentric travel).
    Pass 2: ONE more integration on a 0.01 d grid (anchored at dep_jd) over +-2 d around every candidate; the
    latest candidate whose refined minimum is interior, < PASS_AU and >= MIN_AFTER_DAYS after departure wins."""
    grid = list(np.arange(dep_jd + 2.0, end_jd, 2.0))
    T, D, V = I._integrate(dep_jd, [state], grid, [beta])
    d, v = D[:, 0], V[:, 0]
    k = np.arange(1, len(T) - 1)
    reach = np.maximum.reduce([v[k - 1], v[k], v[k + 1]])          # au/day: how far it can move in 1 day
    cand = k[(d[k] <= d[k - 1]) & (d[k] <= d[k + 1]) & (d[k] - reach < PASS_AU)
             & (T[k] >= dep_jd + MIN_AFTER_DAYS - 3)]
    if len(cand) == 0:
        return None
    segs = []
    for kk in cand:
        jlo = int(math.ceil((T[kk] - 2.0 - dep_jd) / FINE)); jhi = int(math.floor((min(T[kk] + 2.0, end_jd) - dep_jd) / FINE))
        segs.append((jlo, jhi))
    js = sorted(set(j for lo, hi in segs for j in range(lo, hi + 1)))
    Tf, Df, _ = I._integrate(dep_jd, [state], [dep_jd + FINE * j for j in js], [beta])
    jarr = np.array(js); df = Df[:, 0]
    for lo, hi in segs[::-1]:                                     # latest first
        sel = np.where((jarr >= lo) & (jarr <= hi))[0]
        m = sel[int(np.argmin(df[sel]))]
        if m in (sel[0], sel[-1]):                                # not an interior minimum
            continue
        if df[m] < PASS_AU and Tf[m] - dep_jd >= MIN_AFTER_DAYS and Tf[m] <= end_jd:
            return float(dep_jd + FINE * jarr[m]), float(df[m])
    return None


# ------------------------------------------------------------------ borrowed covariances

def _covariance_record(des):
    d = I.sbdb(des)
    c = (d.get("orbit") or {}).get("covariance")
    if not c or not all(l in c.get("labels", []) for l in LABELS):
        return None
    el = {x["name"]: float(x["value"]) for x in c["elements"]}
    if not all(k in el for k in COV_NAMES):
        return None
    lab = c["labels"]; idx = [lab.index(k) for k in LABELS]
    C = np.array(c["data"], dtype=float)[np.ix_(idx, idx)]
    if not np.all(np.isfinite(C)) or np.any(np.diag(C) <= 0):
        return None
    return {"des": des, "name": d.get("object", {}).get("fullname", des).strip(), "C": C.tolist(),
            "cov_epoch": float(c["epoch"]), "data_arc": int(d["orbit"]["data_arc"]),
            "sigma": dict(zip(LABELS, np.sqrt(np.diag(C)).tolist()))}


def pick_borrowed(seed, per_class=5):
    """Seeded choice of per_class real Earth-like NEAs per arc class (a 0.85-1.15, e<0.2, i<12) whose SBDB
    covariance has the six labels. Fetches (and caches) the covariance with integrate.sbdb."""
    d = json.loads(NEO_LIST.read_text())
    F = d["fields"]
    cand = {k: [] for k in CLASSES}
    for row in d["data"]:
        r = dict(zip(F, row))
        try:
            a, e, inc, arc = float(r["a"]), float(r["e"]), float(r["i"]), float(r["data_arc"])
        except (TypeError, ValueError):
            continue
        if not (0.85 <= a <= 1.15 and e < 0.2 and inc < 12):
            continue
        for k, (lo, hi) in CLASSES.items():
            if lo <= arc <= hi:
                cand[k].append(r["pdes"])
    out = {}
    for ci, k in enumerate(CLASSES):
        rng = np.random.default_rng([seed, 2, ci])
        order = [cand[k][j] for j in rng.permutation(len(cand[k]))]
        got = []
        for des in order:
            if len(got) == per_class:
                break
            try:
                rec = _covariance_record(des)
            except Exception as ex:                    # network / parse failure: skip this candidate
                print(f"  skip {des}: {ex}")
                continue
            if rec is not None and CLASSES[k][0] <= rec["data_arc"] <= CLASSES[k][1]:
                got.append(rec)
        out[k] = {"n_candidates": len(cand[k]), "borrowed": got}
        print(f"class {k}: {len(cand[k])} candidates, borrowed {[g['des'] for g in got]}")
    return out


# ------------------------------------------------------------------ orbit-error draws

def _factor(C):
    w, V = np.linalg.eigh(np.asarray(C, float))
    return V * np.sqrt(np.clip(w, 0.0, None))


def _valid(el):
    return 0.0 <= el["e"] < 1.0 and el["q"] > 0.0


def draw_elements(center, C, n, rng):
    """n valid element sets = center + N(0, C) (rejecting e<0, e>=1, q<=0). Returns (list of dicts, n_rejected)."""
    L = _factor(C)
    out, rej, tries = [], 0, 0
    while len(out) < n:
        tries += 1
        if tries > 200:
            raise RuntimeError("cannot draw valid elements from this covariance")
        z = rng.normal(size=(max(2 * (n - len(out)), 8), 6)) @ L.T
        for dz in z:
            el = {k: center[k] + dz[j] for j, k in enumerate(LABELS)}
            if _valid(el):
                out.append(el)
                if len(out) == n:
                    break
            else:
                rej += 1
    return out, rej


# ------------------------------------------------------------------ one object

def window_min_km(T, D, dep_jd):
    m = (T >= dep_jd - TOL) & (T <= dep_jd + 1.0 + TOL)
    dm = np.where(np.isfinite(D[m]), D[m], np.inf).min(axis=0)
    return dm * I.AU_KM


def back_integrate(ep, states, dep_jd, srp):
    betas = [BETA] * len(states) if srp else None
    # A2 only uses [dep, dep + 1 d]: stop AT departure. (Going past it integrates the radially-escaping start
    # back through Earth's centre, where IAS15's step collapses.) The 0.01 d grid is anchored on dep.
    T, D, _ = I.run_back(ep, states, dep_jd, sample_dt=FINE, windows=[(dep_jd, dep_jd + 1.0)], betas=betas)
    return T, D


def decoy_dates(dep_jd, ep, seed, gidx):
    """A8: N_DECOYS dates uniform in [dep + 30 d, ep - 30 d] (none if that span is empty)."""
    lo, hi = dep_jd + DECOY_GAP, ep - DECOY_GAP
    if hi <= lo:
        return []
    return sorted(np.random.default_rng([seed, 7, gidx]).uniform(lo, hi, N_DECOYS).tolist())


def fitted_betas(layout, n_clones, n_total, seed, gidx):
    """A8 srp_fitted: per-particle beta. Control: true. Days: estimate and clones each U(0, 2*BETA) (A/m unknown).
    Month / year / multi-year: estimate = truth*(1 + s*z), clones = estimate*(1 + s*z_i), clipped at 0."""
    b = np.full(n_total, BETA)
    for ci, cls in enumerate(CLASSES):
        r = np.random.default_rng([seed, 5, gidx, ci])
        s0 = layout[cls]
        if cls == "days":
            vals = r.uniform(0.0, 2.0 * BETA, 1 + n_clones)
        else:
            sig = AM_REL[cls]
            est = BETA * (1.0 + sig * r.standard_normal())
            vals = np.concatenate([[est], est * (1.0 + sig * r.standard_normal(n_clones))])
        b[s0: s0 + 1 + n_clones] = np.clip(vals, 0.0, None)
    return b.tolist()


def a2_grid(ep, dep_jd):
    """Exactly the backward sample times I.run_back uses for windows=[(dep, dep + 1)] (A2), so the A2 modes see the
    same samples as run 47564761592."""
    g, t, w0, w1 = [], ep, dep_jd, dep_jd + 1.0
    while t > dep_jd:
        inwin = w0 - 2 <= t <= w1 + 2
        t = max(t - (FINE if inwin else 2.0), dep_jd)
        g.append(t)
    return g


def envelope_grid(ep, dep_jd, decoys):
    """A2 grid plus FINE samples over each decoy day [d, d + 1] (extra output times only: ASSIST interpolates, so
    the trajectory at the A2 times does not depend on them)."""
    g = set(a2_grid(ep, dep_jd))
    n = int(round(1.0 / FINE))
    for d in decoys:
        g.update(d + k * FINE for k in range(n + 1))
    return sorted(g, reverse=True)


def process_object(args):
    dep, covs, n_clones, seed, obj_index, disc, speed_mode = args
    t0 = time.time()
    dep_jd = dep["jd"]
    rng = np.random.default_rng([seed, 1, dep["gidx"]])
    ts = truth_start(dep_jd, rng, speed_mode)         # same seed as in main(): identical truth start
    res = {"dep": dep, "vinf_kms": ts["vinf_kms"], "rows": [], "status": "ok"}
    ep, dpass = disc
    res.update(ep=ep, pass_au=dpass)
    rh, vh = forward_state(dep_jd, ts["state"], BETA, ep)
    try:
        truth = cart_to_kep(eq_to_ecl(rh), eq_to_ecl(vh), ep)
    except ValueError:
        res["status"] = "unbound"
        res["seconds"] = time.time() - t0
        return res
    res["truth_elements"] = {k: truth[k] for k in ("a",) + LABELS}
    states = [elements_to_state(truth, ep)]          # control: exact truth
    layout, rejected = {}, {}
    for ci, cls in enumerate(CLASSES):
        cov = covs[cls][obj_index % len(covs[cls])]
        crng = np.random.default_rng([seed, 3, dep["gidx"], ci])
        est, rj = draw_elements(truth, cov["C"], 1, crng)
        est = est[0]
        clones, rj2 = draw_elements(est, cov["C"], n_clones, crng)
        layout[cls] = len(states)
        rejected[cls] = rj + rj2
        states += [elements_to_state(x, ep) for x in [est] + clones]
    decoys = decoy_dates(dep_jd, ep, seed, dep["gidx"])
    grid = envelope_grid(ep, dep_jd, decoys)
    fb = fitted_betas(layout, n_clones, len(states), seed, dep["gidx"])
    out, tout, dec = {}, {}, {}
    for mode in MODES:
        betas = None if mode == "gravity_only" else ([BETA] * len(states) if mode == "with_srp" else fb)
        T, D, _ = I._integrate(ep, states, grid, betas)
        T = np.asarray(T)
        out[mode] = window_min_km(T, D, dep_jd)
        tout[mode] = ~np.all(np.isfinite(D), axis=0)          # A6: particle ran out of its wall-clock budget
        dec[mode] = [window_min_km(T, D, d) for d in decoys]     # A8: same rule on each decoy day
    for ci, cls in enumerate(CLASSES):
        cov = covs[cls][obj_index % len(covs[cls])]
        s = layout[cls]
        for mode in MODES:
            dm = out[mode]
            cl = dm[s + 1: s + 1 + n_clones]
            frac = float(np.mean(cl < THRESH_KM))
            hits = sum(1 for dd in dec[mode] if np.mean(dd[s + 1: s + 1 + n_clones] < THRESH_KM) >= RECOVER_FRAC)
            res["rows"].append({
                "jcat": dep["jcat"], "name": dep["name"], "era": dep["era"], "dep_jd": dep_jd,
                "dep_date": utc_iso(dep_jd), "disc_jd": ep, "disc_date": utc_iso(ep),
                "years_back": (ep - dep_jd) / 365.25, "class": cls, "cov_des": cov["des"], "mode": mode,
                "frac_depart": frac, "recovered": frac >= RECOVER_FRAC,
                "min_dist_launch_day_km": float(dm[s]),
                "clone_median_min_dist_km": float(np.median(cl)),
                "control_min_dist_km": float(dm[0]), "n_clones": n_clones,
                "n_timeout": int(tout[mode][s + 1: s + 1 + n_clones].sum()),
                "control_timeout": bool(tout[mode][0]), "n_rejected_draws": rejected[cls],
                "vinf_kms": ts["vinf_kms"], "pass_au": dpass,
                "n_decoys": len(decoys), "decoy_hits": hits,
                "am_est": (fb[s] / BETA * 0.01) if mode == "srp_fitted" else (0.01 if mode == "with_srp" else 0.0)})
    res["seconds"] = time.time() - t0
    return res


# ------------------------------------------------------------------ cells

def colour(n, rec):
    """A2: green if recovery >= 80 % with n >= 8; red if recovery <= 20 %; otherwise amber. n = 0: 'empty'.
    Integer arithmetic (no float rounding at exactly 80 % / 20 %)."""
    if n == 0:
        return "empty"
    if rec * 5 >= 4 * n and n >= 8:
        return "green"
    if rec * 5 <= n:
        return "red"
    return "amber"


def gate_verdict(rows, gate_modes=("with_srp",)):
    """A3 item 4 / A4 item 1: the run is valid only if, in every gated mode, the zero-error control is recovered
    (minimum distance on launch day < 75,000 km) for at least 95 % of surviving objects. Also reports, for every
    mode, control recovery per years-back bin (A4 item 2) and the oldest bin up to which it stays >= 95 %."""
    out = {}
    for m in MODES:
        ctl, yrs = {}, {}
        for r in rows:
            if r["mode"] == m:
                k = r["jcat"] + str(r["dep_jd"])
                ctl[k] = r["control_min_dist_km"] < THRESH_KM
                yrs[k] = r["years_back"]
        n, ok = len(ctl), sum(ctl.values())
        by_bin, through = {}, None
        for k, (lo, hi) in enumerate(BINS):
            sel = [kk for kk in ctl if bin_of(yrs[kk]) == k]
            nb, okb = len(sel), sum(ctl[kk] for kk in sel)
            by_bin[f"{lo}-{hi}"] = {"n": nb, "control_recovered": okb, "fraction": (okb / nb if nb else None),
                                    "at_least_95pct": bool(nb and okb * 20 >= 19 * nb)}
        for k, (lo, hi) in enumerate(BINS):                       # contiguous from the youngest bin
            v = by_bin[f"{lo}-{hi}"]
            if v["n"] and not v["at_least_95pct"]:
                break
            if v["n"]:
                through = f"{lo}-{hi}"
        out[m] = {"n_objects": n, "control_recovered": ok, "fraction": (ok / n if n else None),
                  "gated": m in gate_modes, "passed": bool(n and ok * 20 >= 19 * n),
                  "by_years_back": by_bin, "control_ok_through_bin": through,
                  "label": ("model-mismatch mode: the truth carries sunlight pressure that this mode ignores; "
                            "no sweep claim may rest on a cell older than the bin where control recovery "
                            "drops below 95%") if m == "gravity_only" else "best case (sunlight pressure on)"}
    valid = all(v["passed"] for v in out.values() if v["gated"]) and any(v["gated"] for v in out.values())
    return out, valid


def bin_of(years):
    for k, (lo, hi) in enumerate(BINS):
        if lo <= years < hi or (k == len(BINS) - 1 and years == hi):
            return k
    return None


def make_cells(rows, passed=None):
    """passed: {mode: bool}; a mode whose control gate failed gets colour 'uncoloured' in every cell (A3)."""
    cells = {m: {c: {} for c in CLASSES} for m in MODES}
    for m in MODES:
        for c in CLASSES:
            for k, (lo, hi) in enumerate(BINS):
                sel = [r for r in rows if r["mode"] == m and r["class"] == c and bin_of(r["years_back"]) == k]
                n, rec = len(sel), sum(1 for r in sel if r["recovered"])
                n_to = sum(int(float(r.get("n_timeout", 0) or 0)) for r in sel)
                fa_h = sum(int(float(r.get("decoy_hits", 0) or 0)) for r in sel)       # A8
                fa_n = sum(int(float(r.get("n_decoys", 0) or 0)) for r in sel)
                n_cl = sum(int(float(r.get("n_clones", 0) or 0)) for r in sel)
                too_many = n_cl > 0 and n_to * 20 > n_cl          # A6: > 5 % of a cell's clones timed out
                col = colour(n, rec) if (passed is None or passed.get(m, True)) else "uncoloured"
                cells[m][c][f"{lo}-{hi}"] = {"n": n, "recovered": rec, "rate": (rec / n if n else None),
                                              "clones_timed_out": n_to,
                                              "decoy_hits": fa_h, "decoys": fa_n,
                                              "false_alarm_rate": (fa_h / fa_n if fa_n else None),
                                              "colour": "uncoloured" if too_many else col,
                                              **({"note": "A6: >5% of clones timed out"} if too_many else {}),
                                              **({"label": "model-mismatch mode"} if m == "gravity_only" else {})}
    return cells


# ------------------------------------------------------------------ provenance, checkpoints

def _sha256(path):
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for ch in iter(lambda: f.read(1 << 22), b""):
            h.update(ch)
    return h.hexdigest()


def provenance():
    """Software versions, ephemeris file checksums and the git commit (written to cells.json)."""
    import importlib.metadata as md
    import platform, subprocess
    ver = {}
    for pkg in ("rebound", "reboundx", "assist", "jplephem", "numpy", "scipy"):
        try:
            ver[pkg] = md.version(pkg)
        except Exception:
            ver[pkg] = None
    files = ([os.environ.get("HH_EPH_PLANETS", ""), os.environ.get("HH_EPH_ASTEROIDS", "")]
             if I.backend() == "assist" else [str(I.EPH)])
    eph = {}
    for f in files:
        eph[os.path.basename(f) or f] = _sha256(f) if f and os.path.isfile(f) else None

    def git(*a):
        try:
            return subprocess.run(["git", *a], cwd=ROOT, capture_output=True, text=True, timeout=30).stdout.strip()
        except Exception:
            return ""
    return {"python": platform.python_version(), "backend": I.backend(), "versions": ver, "ephemeris_sha256": eph,
            "git_commit": os.environ.get("GITHUB_SHA") or git("rev-parse", "HEAD"),
            "git_dirty": bool(git("status", "--porcelain", "--", "hh", "tests")),
            "hh_backend": I.backend()}


_STR_COLS = {"jcat", "name", "era", "dep_date", "disc_date", "class", "cov_des", "mode"}


def _load_rows(path):
    rows = []
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            row = {}
            for k, v in r.items():
                row[k] = v if k in _STR_COLS else (v == "True" if k in ("recovered", "control_timeout") else float(v))
            rows.append(row)
    return rows


# ------------------------------------------------------------------ main

def _discover(a):
    """Forward pass for one departure (worker-safe): (ep, closest pass) or None."""
    d, seed, speed_mode = a
    rng = np.random.default_rng([seed, 1, d["gidx"]])
    ts = truth_start(d["jd"], rng, speed_mode)
    return find_discovery(d["jd"], ts["state"])


def _key(d):
    return d["jcat"] + str(d["jd"])


def summarize(rows, params, n_drawn, n_nopass, n_unbound, borrowed_summary, gate_modes, prov, runtime,
              missing=None):
    """cells.json content: shared by the single run and by --combine, so both give identical cells.
    borrowed_summary = {"borrowed_objects": {...}, "n_candidates_per_class": {...}}."""
    gate, valid = gate_verdict(rows, gate_modes) if rows else ({}, False)
    status = "valid" if valid else "FAILED: control gate not met, no cells coloured (any mode)"
    if missing:
        valid = False
        status = f"FAILED: incomplete run, {len(missing)} departures missing, no cells coloured"
    return {
        "params": params,
        "n_drawn": n_drawn, "n_surviving": len(rows) // (len(CLASSES) * len(MODES)),
        "excluded": {"no_earth_pass": n_nopass, "unbound_or_invalid_orbit_at_discovery": n_unbound,
                     "total": n_nopass + n_unbound},
        **borrowed_summary,
        "backend": I.backend(),
        "run_valid": valid,
        "run_status": status,
        "missing_departures": missing or [],
        "control_gate": gate,
        "cells": make_cells(rows, {m: valid for m in MODES}) if rows else {},     # failed gate: NO cell coloured
        "provenance": prov,
        "runtime_seconds": runtime,
    }


def _print_cells(summary):
    print(json.dumps({k: summary[k] for k in ("backend", "n_drawn", "n_surviving", "excluded", "run_status",
                                              "control_gate", "runtime_seconds")}, indent=1))
    for m in MODES:
        print(m)
        for c in CLASSES:
            print(f"  {c:11s}", "  ".join(f"{b}: {v['recovered']}/{v['n']} {v['colour']}"
                                        for b, v in summary["cells"].get(m, {}).get(c, {}).items()))


DEP_COLS = ["didx", "jcat", "name", "era", "dep_date", "dep_jd", "status", "disc_date", "years_back", "pass_au",
            "vinf_kms", "seconds"]


def combine(x):
    """Merge shard directories (written by `--shard I --n-shards N`) into one cells.json, using the same
    functions as a single run. Fails loudly if a drawn departure is missing or duplicated."""
    t0 = time.time()
    out = Path(x.out) if Path(x.out).is_absolute() else ROOT / x.out
    out.mkdir(parents=True, exist_ok=True)
    metas, dep_rows, obj_rows = [], [], []
    for dname in x.combine:
        dd = Path(dname)
        metas.append(json.loads((dd / "shard.json").read_text()))
        with open(dd / "departures.csv", newline="") as f:
            dep_rows += list(csv.DictReader(f))
        if (dd / "objects.csv").exists():
            obj_rows += _load_rows(dd / "objects.csv")
    m0 = metas[0]
    for m in metas[1:]:
        for k in ("params", "borrowed"):
            if m[k] != m0[k]:
                raise SystemExit(f"shards disagree on {k}: {m0['shard']} vs {m['shard']}")
    P = m0["params"]
    expected = draw_departures(load_departures(), P["n_objects"], P["seed"])
    exp_keys = {_key(d) for d in expected}
    seen = {}
    for r in dep_rows:
        k = r["jcat"] + str(float(r["dep_jd"]))
        if k in seen:
            raise SystemExit(f"departure {r['jcat']} appears in more than one shard (or twice in one)")
        seen[k] = r
    unknown = set(seen) - exp_keys
    if unknown:
        raise SystemExit(f"departures not part of the draw: {sorted(unknown)}")
    n_per = len(CLASSES) * len(MODES)
    by_obj = {}
    for r in obj_rows:
        by_obj.setdefault(r["jcat"] + str(r["dep_jd"]), []).append(r)
    missing = []
    for d in expected:
        k = _key(d); r = seen.get(k)
        if r is None or r["status"] == "?" or (r["status"] == "ok" and len(by_obj.get(k, [])) != n_per):
            missing.append(d["jcat"])
    if missing and not x.allow_incomplete:
        raise SystemExit(f"{len(missing)} drawn departures missing from the shards: {missing}")
    rows = [r for d in expected for r in by_obj.get(_key(d), []) if seen.get(_key(d), {}).get("status") == "ok"]
    n_nopass = sum(1 for r in seen.values() if r["status"] == "no_pass")
    n_unbound = sum(1 for r in seen.values() if r["status"] == "unbound")
    shards = [{"shard": m["shard"], "n_shards": m["n_shards"], "run_id": m["provenance"].get("github_run_id"),
               "git_commit": m["provenance"].get("git_commit"), "versions": m["provenance"].get("versions"),
               "ephemeris_sha256": m["provenance"].get("ephemeris_sha256"), "seconds": m.get("seconds")}
              for m in metas]
    consistent = all((s["git_commit"], json.dumps(s["versions"], sort_keys=True), json.dumps(s["ephemeris_sha256"], sort_keys=True))
                     == (shards[0]["git_commit"], json.dumps(shards[0]["versions"], sort_keys=True),
                         json.dumps(shards[0]["ephemeris_sha256"], sort_keys=True)) for s in shards)
    prov = dict(metas[0]["provenance"], shards=shards, provenance_consistent=consistent,
                combined_at_commit=os.environ.get("GITHUB_SHA", ""))
    summary = summarize(rows, P, len(expected), n_nopass, n_unbound, m0["borrowed"],
                        [g for g in x.gate_modes.split(",") if g], prov,
                        sum((s["seconds"] or 0.0) for s in shards), missing=missing)
    # the backend is the SHARDS' (combine itself integrates nothing); older shards lack the field: infer from files
    def _shard_backend(m):
        pv = m["provenance"]
        return pv.get("backend") or ("assist" if any(k.endswith(".440") for k in (pv.get("ephemeris_sha256") or {}))
                                     else "nbody")
    backs = {_shard_backend(m) for m in metas}
    summary["backend"] = backs.pop() if len(backs) == 1 else "MIXED"
    if summary["backend"] == "MIXED":
        consistent = False
    if not consistent:
        summary["run_valid"] = False
        summary["run_status"] = "FAILED: shards ran with different commits, versions or ephemeris files"
        summary["cells"] = make_cells(rows, {m: False for m in MODES}) if rows else {}
    with open(out / "objects.csv", "w", newline="") as f:
        if rows:
            w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)
    with open(out / "departures.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=DEP_COLS); w.writeheader()
        for d in expected:
            r = seen.get(_key(d))
            if r:
                w.writerow({k: r.get(k, "") for k in DEP_COLS})
    (out / "cells.json").write_text(json.dumps(summary, indent=1))
    print(f"combined {len(metas)} shards in {time.time() - t0:.1f}s", flush=True)
    _print_cells(summary)
    return summary


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-objects", type=int, default=60)
    ap.add_argument("--clones", type=int, default=100)
    ap.add_argument("--seed", type=int, default=20261205)
    ap.add_argument("--out", default="results/envelope")
    ap.add_argument("--workers", type=int, default=2)
    ap.add_argument("--gate-modes", default="with_srp",
                    help="modes whose zero-error control must be recovered for >=95%% of objects (A3 item 4, A4 "
                         "item 1: with_srp only)")
    ap.add_argument("--resume", action="store_true",
                    help="keep rows already in <out>/objects.csv (one block per finished object) and skip those objects")
    ap.add_argument("--speed-mode", choices=["excess", "relative"], default="excess",
                    help="excess: v_inf is the hyperbolic excess speed (default); relative: speed at the offset")
    ap.add_argument("--shard", type=int, default=0, help="this shard (draw index %% n_shards == shard)")
    ap.add_argument("--n-shards", type=int, default=1)
    ap.add_argument("--combine", nargs="+", metavar="DIR", help="merge shard directories into <out>/cells.json")
    ap.add_argument("--allow-incomplete", action="store_true",
                    help="with --combine: do not stop on missing departures; mark the run FAILED instead")
    x = ap.parse_args(argv)
    if x.combine:
        return combine(x)
    if not (0 <= x.shard < x.n_shards):
        raise SystemExit("need 0 <= --shard < --n-shards")
    base = Path(x.out) if Path(x.out).is_absolute() else ROOT / x.out
    out = base / f"shard_{x.shard}" if x.n_shards > 1 else base
    out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()

    def stamp(msg):
        print(f"[{time.time() - t0:7.1f}s] {msg}", flush=True)

    deps = load_departures()
    drawn_all = draw_departures(deps, x.n_objects, x.seed)
    for i, d in enumerate(drawn_all):
        d["didx"] = i
    drawn = [d for d in drawn_all if d["didx"] % x.n_shards == x.shard]      # BEFORE the forward pass
    stamp(f"drew {len(drawn_all)} departures, shard {x.shard}/{x.n_shards} keeps {len(drawn)}")
    borrowed = pick_borrowed(x.seed)
    covs = {c: borrowed[c]["borrowed"] for c in CLASSES}
    short = [c for c in CLASSES if len(covs[c]) == 0]
    if short:
        raise SystemExit(f"no usable covariance for class(es) {short}")
    stamp("borrowed covariances ready")
    borrowed_summary = {
        "borrowed_objects": {c: [{"des": b["des"], "name": b["name"], "data_arc_days": b["data_arc"],
                                   "cov_epoch": b["cov_epoch"], "sigma": b["sigma"]} for b in borrowed[c]["borrowed"]]
                             for c in CLASSES},
        "n_candidates_per_class": {c: borrowed[c]["n_candidates"] for c in CLASSES}}

    pool = None
    if x.workers > 1:
        import multiprocessing as mp
        pool = mp.get_context("fork").Pool(x.workers, initializer=I.reset_ephem)
    try:
        # forward passes (truth to 2026-12-01, last Earth pass): cached per shard for --resume
        disc_path = out / "discovery.json"
        cache = json.loads(disc_path.read_text()) if (x.resume and disc_path.exists()) else {}
        todo = [d for d in drawn if _key(d) not in cache]
        jobs = [(d, x.seed, x.speed_mode) for d in todo]
        for d, r in zip(todo, (pool.imap(_discover, jobs) if pool else map(_discover, jobs))):
            cache[_key(d)] = list(r) if r is not None else None
            disc_path.write_text(json.dumps(cache))
            stamp(f"forward pass {d['jcat']}: {'no pass' if r is None else 'pass at %.1f yr' % ((r[0] - d['jd']) / 365.25)}")
        pre = [tuple(cache[_key(d)]) if cache[_key(d)] is not None else None for d in drawn]
        surv = [(d, p) for d, p in zip(drawn, pre) if p is not None]
        n_nopass = len(drawn) - len(surv)
        stamp(f"forward passes done: {len(surv)} survive, {n_nopass} excluded (no Earth pass < 0.05 au >= 365 d "
              "after departure)")

        results = []
        done_rows = {}
        csv_path = out / "objects.csv"
        if x.resume and csv_path.exists():
            for r in _load_rows(csv_path):
                done_rows.setdefault(r["jcat"] + str(r["dep_jd"]), []).append(r)
            stamp(f"resume: {len(done_rows)} objects already finished")
        else:
            csv_path.unlink(missing_ok=True)
        unb_path = out / "unbound.txt"                 # unbound objects have no rows: remember them for --resume
        unb_done = set(unb_path.read_text().split()) if (x.resume and unb_path.exists()) else set()
        if not x.resume:
            unb_path.unlink(missing_ok=True)
        for d, p in surv:
            if _key(d) in unb_done:
                results.append({"dep": d, "status": "unbound", "rows": [], "seconds": 0.0, "vinf_kms": "", "ep": p[0]})
            elif _key(d) in done_rows:
                results.append({"dep": d, "status": "ok", "rows": done_rows[_key(d)], "seconds": 0.0,
                                "vinf_kms": done_rows[_key(d)][0].get("vinf_kms", ""), "ep": p[0]})
        # the covariance rotation index is the DRAW position (same in every shard, known before any forward pass)
        args = [(d, covs, x.clones, x.seed, d["didx"], p, x.speed_mode) for d, p in surv
                if _key(d) not in done_rows and _key(d) not in unb_done]

        def checkpoint(r):
            """Append one finished object's rows to objects.csv at once (a timeout loses nothing)."""
            results.append(r)
            stamp(f"{r['dep']['jcat']} {r['dep']['name'][:30]}: {r['status']} {r['seconds']:.0f}s "
                  f"(years back {(r.get('ep', 0) - r['dep']['jd']) / 365.25:.1f})")
            if r["status"] == "unbound":
                with open(unb_path, "a") as f:
                    f.write(_key(r["dep"]) + "\n")
            if r["status"] == "ok" and r["rows"]:
                new = not csv_path.exists()
                with open(csv_path, "a", newline="") as f:
                    w = csv.DictWriter(f, fieldnames=list(r["rows"][0].keys()))
                    if new:
                        w.writeheader()
                    w.writerows(r["rows"]); f.flush(); os.fsync(f.fileno())

        for r in (pool.imap(process_object, args) if pool else map(process_object, args)):
            checkpoint(r)
    finally:
        if pool:
            pool.terminate()

    unbound = [r for r in results if r["status"] == "unbound"]
    rows = [row for r in results if r["status"] == "ok" for row in r["rows"]]
    with open(out / "departures.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=DEP_COLS); w.writeheader()
        done = {_key(r["dep"]): r for r in results}
        for d, p in zip(drawn, pre):
            r = done.get(_key(d))
            w.writerow({"didx": d["didx"], "jcat": d["jcat"], "name": d["name"], "era": d["era"],
                        "dep_date": utc_iso(d["jd"]), "dep_jd": d["jd"],
                        "status": "no_pass" if p is None else (r["status"] if r else "?"),
                        "disc_date": utc_iso(p[0]) if p else "", "years_back": (p[0] - d["jd"]) / 365.25 if p else "",
                        "pass_au": p[1] if p else "", "vinf_kms": r["vinf_kms"] if r else "",
                        "seconds": round(r["seconds"], 1) if r else ""})
    params = {"speed_mode": x.speed_mode, "n_objects": x.n_objects, "clones": x.clones, "seed": x.seed, "beta": BETA,
              "end_jd": END_JD, "threshold_km": THRESH_KM, "recover_frac": RECOVER_FRAC, "bins": BINS}
    prov = provenance()
    prov["github_run_id"] = os.environ.get("GITHUB_RUN_ID")
    runtime = time.time() - t0
    if x.n_shards > 1:
        (out / "shard.json").write_text(json.dumps({
            "shard": x.shard, "n_shards": x.n_shards, "params": params, "borrowed": borrowed_summary,
            "provenance": prov, "seconds": runtime, "n_own": len(drawn), "n_no_pass": n_nopass,
            "n_unbound": len(unbound)}, indent=1))
        stamp(f"shard {x.shard} done: {len(rows) // (len(CLASSES) * len(MODES))} objects, {len(unbound)} unbound, "
              f"{n_nopass} no pass")
        return None
    summary = summarize(rows, params, len(drawn), n_nopass, len(unbound), borrowed_summary,
                        [g for g in x.gate_modes.split(",") if g], prov, runtime)
    (out / "cells.json").write_text(json.dumps(summary, indent=1))
    _print_cells(summary)
    return summary


if __name__ == "__main__":
    main()
