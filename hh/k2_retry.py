"""K2 retry (PROTOCOL A7): the method proof re-run with JPL's current orbit for each known artificial object,
INCLUDING its fitted non-gravitational (solar radiation pressure) term, sampled jointly with the elements.

The original method proof used early MPEC orbits, gravity only (2020 SO one-month arc, 2022 UQ1 one-day arc).
This tests the integrator and departure test given the best available orbit. It does not test what discovery-time
data could do; that is what the envelope (A2) measures.
"""
import json, math, sys
import numpy as np
from hh.integrate import sbdb, run_back, kep_to_cart, ecl_to_eq, GM, AU_KM

TARGETS = [("2020 SO", 2439389.0222, "Surveyor 2 Centaur, launched 1966-09-20 12:32 UTC"),
           ("2022 UQ1", 2459503.8986, "Lucy Centaur V upper stage, launched 2021-10-16 09:34 UTC"),
           ("2018 CN41", 2458156.3646, "Falcon Heavy upper stage with Tesla, launched 2018-02-06 20:45 UTC")]
NONSTD = {"ALN", "NM", "NN", "NK", "R0", "DT"}     # a g(r) other than 1/r^2 would make A1 -> beta invalid
THRESH_AU = 0.0005                                 # 75,000 km, as in A1/A2
N, SEED = 300, 20261206


def clones(d, n, seed):
    if "orbit" not in d:
        raise LookupError(f"JPL SBDB has no orbit: {d.get('message', 'no orbit field')}")
    """Nominal + n clones: (ep, states, A1 values au/d^2, list of sampled non-grav names, note)."""
    orb = d["orbit"]; c = orb["covariance"]; lab = c["labels"]
    el = {x["name"]: float(x["value"]) for x in c["elements"]}
    mp = {x["name"]: x for x in (orb.get("model_pars") or [])}
    keys, alias = ["e", "q", "tp", "node", "peri", "i"], {"node": "om", "peri": "w"}
    mean = [el[alias.get(k, k)] for k in keys]
    ng = [k for k in ("A1", "A2", "A3") if k in lab and k in mp]
    mean += [float(mp[k]["value"]) for k in ng]
    idx = [lab.index(k) for k in keys + ng]
    C = np.array(c["data"], dtype=float)[np.ix_(idx, idx)]
    S = np.vstack([mean, np.random.default_rng(seed).multivariate_normal(mean, C, size=n)])
    a1_fixed = float(mp["A1"]["value"]) if ("A1" in mp and "A1" not in ng) else None
    note = []
    if NONSTD & set(mp):
        note.append(f"non-standard g(r) parameters present {sorted(NONSTD & set(mp))}: A1 -> beta assumes 1/r^2")
    if any(k in mp for k in ("A2", "A3")):
        note.append("A2/A3 present in JPL's model; only the radial A1 term is integrated")
    if not mp:
        note.append("JPL orbit has no non-grav term; gravity only")
    ep = float(c["epoch"]); states, a1 = [], []
    for row in S:
        e, q, tp, om, w, inc = row[:6]
        a = q / (1 - e)
        M = math.sqrt(GM / a ** 3) * (ep - tp)
        r, v = kep_to_cart(a, e, math.radians(inc), math.radians(om), math.radians(w), M)
        states.append((ecl_to_eq(r), ecl_to_eq(v)))
        a1.append(float(row[6 + ng.index("A1")]) if "A1" in ng else (a1_fixed or 0.0))
    return ep, states, a1, ng, note


def one(des, L, label, srp):
    d = sbdb(des)
    ep, st, a1, ng, note = clones(d, N, SEED)
    betas = [x / GM for x in a1] if srp else None
    T, D, _ = run_back(ep, st, L - 2, sample_dt=0.01, windows=[(L - 2, L + 12)], betas=betas)
    m = (T >= L) & (T <= L + 1)
    dmin = np.where(np.isfinite(D[m]), D[m], np.inf).min(axis=0)
    w = (T >= L - 2) & (T <= L + 12)
    k = D[w].argmin(axis=0)
    orb = d["orbit"]
    return {"des": des, "launch": label, "launch_jd": L, "srp": srp, "clones": N, "cov_epoch": ep,
            "jpl_soln": orb.get("soln_date"), "data_arc_days": orb.get("data_arc"), "n_obs": orb.get("n_obs_used"),
            "first_obs": orb.get("first_obs"), "last_obs": orb.get("last_obs"),
            "model_pars": {p["name"]: [p.get("value"), p.get("sigma")] for p in (orb.get("model_pars") or [])},
            "sampled_nongrav": ng, "notes": note,
            "nominal_min_dist_launch_day_km": float(dmin[0] * AU_KM),
            "frac_depart": float((dmin[1:] < THRESH_AU).mean()),
            "dmin_launch_day_km_pct": [float(x * AU_KM) for x in np.percentile(dmin[1:], [0, 5, 50, 95])],
            "nominal_ca_jd": float(T[w][k[0]]), "nominal_ca_km": float(D[w][k[0], 0] * AU_KM),
            "pass": bool(srp and (dmin[1:] < THRESH_AU).mean() >= 0.05)}


if __name__ == "__main__":
    out = []
    for des, L, label in TARGETS:
        for srp in (True, False):
            try:
                r = one(des, L, label, srp)
            except Exception as ex:                 # report, never hide
                r = {"des": des, "srp": srp, "error": f"{type(ex).__name__}: {ex}"}
            print(json.dumps(r), flush=True)
            out.append(r)
    errors = [r for r in out if "error" in r]
    passed = sum(1 for r in out if r.get("srp") and r.get("pass"))
    summary = {"results": out, "passed_with_srp": passed,
               "k2_pass": None if errors else passed >= 2, "void": bool(errors)}
    json.dump(summary, open("results/k2_retry.json", "w"), indent=1)
    if errors:                                   # a run that could not test an object is VOID, never a FAIL
        print(f"K2 retry VOID: {len(errors)} of {len(out)} runs could not load or integrate their object")
        sys.exit(1)
    print(f"K2 retry: {passed} of 3 recovered with SRP; K2 {'PASS' if passed >= 2 else 'FAIL'}")
