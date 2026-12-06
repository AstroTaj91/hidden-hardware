"""PROTOCOL A9: T3 check of the envelope's key cells with an independent integrator (hh.cowell).

  python -m hh.t3_check --cad                     # method proof: Cowell vs JPL CAD (1991 VG, 2014 WX202, 2011 UD21)
  python -m hh.t3_check --list A8_OBJECTS_CSV      # print the key objects (15-67 yr), one index per line
  python -m hh.t3_check --object K --a8 A8_OBJECTS_CSV --out DIR --workers 4
  python -m hh.t3_check --combine DIR... --a8 A8_OBJECTS_CSV --out OUT

The truth, estimates, clones and fitted betas are rebuilt with the same envelope functions and seeds as run
47573673458 (the truth's forward pass uses ASSIST, as there): only the backward integration is replaced.
"""
import argparse
import csv
import json
import os
import time
import urllib.parse
import urllib.request
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from hh import envelope as E

KEY_CLASSES = ("year", "multi-year")
KEY_MODES = ("with_srp", "srp_fitted")
KEY_BINS = (2, 3)                       # 15-30, 30-67 yr
N_CLONES, SEED, N_OBJECTS = 100, 20261205, 60
BUDGET_S = 600.0                        # per particle; a timeout counts as not recovered (as A6)

_C = None


def _cowell():
    global _C
    if _C is None:
        from hh.cowell import Cowell
        _C = Cowell()
    return _C


def _job(a):
    ep, r, v, beta, dep, ts = a
    return _cowell().launch_day_min_km(ep, r, v, beta, dep, ts, budget_s=BUDGET_S)


def a8_rows(path):
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def key_objects(rows):
    """Sorted list of (jcat, dep_jd) for the objects scored in the 15-67 yr bins."""
    keys = {(r["jcat"], float(r["dep_jd"])) for r in rows if E.bin_of(float(r["years_back"])) in KEY_BINS}
    return sorted(keys, key=lambda k: (k[1], k[0]))


def rebuild(jcat, dep_jd):
    """The draw entry, covariances, discovery epoch and particle states exactly as process_object builds them."""
    drawn = E.draw_departures(E.load_departures(), N_OBJECTS, SEED)
    idx = [i for i, d in enumerate(drawn) if d["jcat"] == jcat and abs(d["jd"] - dep_jd) < 1e-6]
    if len(idx) != 1:
        raise SystemExit(f"{jcat} {dep_jd}: not found once in the A2 draw")
    didx = idx[0]
    dep = dict(drawn[didx], didx=didx)
    borrowed = E.pick_borrowed(SEED)
    covs = {c: borrowed[c]["borrowed"] for c in E.CLASSES}
    rng = np.random.default_rng([SEED, 1, dep["gidx"]])
    ts = E.truth_start(dep["jd"], rng, "excess")
    disc = E.find_discovery(dep["jd"], ts["state"])
    if disc is None:
        raise SystemExit(f"{jcat}: no discovery pass (A8 had one)")
    ep = disc[0]
    rh, vh = E.forward_state(dep["jd"], ts["state"], E.BETA, ep)
    truth = E.cart_to_kep(E.eq_to_ecl(rh), E.eq_to_ecl(vh), ep)
    states = [E.elements_to_state(truth, ep)]
    layout = {}
    for ci, cls in enumerate(E.CLASSES):
        cov = covs[cls][didx % len(covs[cls])]
        crng = np.random.default_rng([SEED, 3, dep["gidx"], ci])
        est, _ = E.draw_elements(truth, cov["C"], 1, crng)
        clones, _ = E.draw_elements(est[0], cov["C"], N_CLONES, crng)
        layout[cls] = len(states)
        states += [E.elements_to_state(x, ep) for x in [est[0]] + clones]
    fb = E.fitted_betas(layout, N_CLONES, len(states), SEED, dep["gidx"])
    return dep, ep, states, layout, fb


def build_jobs(k, a8_csv):
    """The particle jobs of key object k, in a fixed order (control first), and their keys."""
    rows = a8_rows(a8_csv)
    jcat, dep_jd = key_objects(rows)[k]
    dep, ep, states, layout, fb = rebuild(jcat, dep_jd)
    a8_ep = {float(r["disc_jd"]) for r in rows if r["jcat"] == jcat and abs(float(r["dep_jd"]) - dep_jd) < 1e-6}
    if not any(abs(ep - e) < 1e-6 for e in a8_ep):
        raise SystemExit(f"{jcat}: rebuilt discovery epoch {ep} differs from A8's {sorted(a8_ep)}")
    win = [t for t in E.a2_grid(ep, dep["jd"]) if dep["jd"] - E.TOL <= t <= dep["jd"] + 1.0 + E.TOL]
    jobs, keys = [], []
    jobs.append((ep, *states[0], E.BETA, dep["jd"], win)); keys.append(("control", "-", -1))
    for cls in KEY_CLASSES:
        s = layout[cls]
        for mode in KEY_MODES:
            for j in range(s, s + 1 + N_CLONES):
                beta = E.BETA if mode == "with_srp" else fb[j]
                jobs.append((ep, *states[j], beta, dep["jd"], win)); keys.append((cls, mode, j - s))
    return jcat, dep_jd, ep, jobs, keys


def finish_object(k, jcat, dep_jd, ep, keys, dist, seconds, out, extra=None):
    res = {"jcat": jcat, "dep_jd": dep_jd, "disc_jd": ep, "years_back": (ep - dep_jd) / 365.25,
           "control_km": dist[0], "cells": {}, "seconds": seconds}
    res.update(extra or {})
    for cls in KEY_CLASSES:
        for mode in KEY_MODES:
            d = np.array([x for kk, x in zip(keys, dist) if kk[0] == cls and kk[1] == mode])
            cl = d[1:]
            frac = float(np.mean(np.where(np.isfinite(cl), cl, np.inf) < E.THRESH_KM))
            res["cells"][f"{cls}|{mode}"] = {"frac_depart": frac, "recovered": frac >= E.RECOVER_FRAC,
                                             "est_km": float(d[0]), "clone_median_km": float(np.nanmedian(cl)),
                                             "n_timeout": int(np.sum(~np.isfinite(cl)))}
    Path(out).mkdir(parents=True, exist_ok=True)
    (Path(out) / f"t3_{k:02d}.json").write_text(json.dumps(res, indent=1))
    print(json.dumps({"k": k, "jcat": jcat, "years_back": round(res["years_back"], 1),
                      "control_km": round(dist[0]) if np.isfinite(dist[0]) else None,
                      "seconds": round(seconds)}), flush=True)
    return res


def run_object(k, a8_csv, out, workers):
    t0 = time.time()
    jcat, dep_jd, ep, jobs, keys = build_jobs(k, a8_csv)
    with Pool(workers) as p:
        dist = p.map(_job, jobs, chunksize=4)
    return finish_object(k, jcat, dep_jd, ep, keys, dist, time.time() - t0, out)


def run_part(k, part, n_parts, a8_csv, out, workers):
    """PROTOCOL A11: particles i with i % n_parts == part (same jobs, same code, same seeds)."""
    t0 = time.time()
    jcat, dep_jd, ep, jobs, keys = build_jobs(k, a8_csv)
    idx = [i for i in range(len(jobs)) if i % n_parts == part]
    with Pool(workers) as p:
        dist = p.map(_job, [jobs[i] for i in idx], chunksize=1)
    Path(out).mkdir(parents=True, exist_ok=True)
    (Path(out) / f"part_{k:02d}_{part:02d}.json").write_text(json.dumps(
        {"k": k, "jcat": jcat, "part": part, "n_parts": n_parts, "n_jobs": len(jobs), "indices": idx,
         "dist": [float(x) for x in dist], "seconds": time.time() - t0}))
    print(json.dumps({"k": k, "part": part, "n": len(idx), "seconds": round(time.time() - t0)}), flush=True)


def merge_parts(k, part_dirs, a8_csv, out):
    """PROTOCOL A11: join an object's parts into the same t3_KK.json run_object writes; every particle once."""
    jcat, dep_jd, ep, jobs, keys = build_jobs(k, a8_csv)
    dist, secs, seen = [None] * len(jobs), 0.0, set()
    files = sorted(f for d in part_dirs for f in Path(d).glob(f"part_{k:02d}_*.json"))
    n_parts = None
    for f in files:
        p = json.loads(f.read_text())
        if p["n_jobs"] != len(jobs) or p["jcat"] != jcat:
            raise SystemExit(f"{f}: built for a different job list")
        n_parts = p["n_parts"]
        for i, x in zip(p["indices"], p["dist"]):
            if i in seen:
                raise SystemExit(f"particle {i} of object {k} appears twice")
            seen.add(i); dist[i] = x
        secs += p["seconds"]
    missing = [i for i, x in enumerate(dist) if x is None]
    if missing:
        raise SystemExit(f"object {k}: {len(missing)} particles missing (parts found: {len(files)})")
    return finish_object(k, jcat, dep_jd, ep, keys, dist, secs, out, {"a11_parts": n_parts})


def combine(dirs, a8_csv, out):
    rows = a8_rows(a8_csv)
    keys = key_objects(rows)
    t3, src = {}, {}
    for d in dirs:
        for f in Path(d).glob("t3_*.json"):
            r = json.loads(f.read_text())
            key = (r["jcat"], r["dep_jd"])
            if key in t3:
                raise SystemExit(f"object {key} has two result files: {src[key]} and {f}")
            t3[key], src[key] = r, str(f)
    missing = [k for k in keys if k not in t3]
    a8 = {(r["jcat"], float(r["dep_jd"]), r["class"], r["mode"]): r for r in rows}
    cells, pairs = {}, []
    for (jcat, dep_jd) in keys:
        if (jcat, dep_jd) not in t3:
            continue
        r = t3[(jcat, dep_jd)]
        b = E.bin_of(r["years_back"])
        for ck, c in r["cells"].items():
            cls, mode = ck.split("|")
            ref = a8[(jcat, dep_jd, cls, mode)]
            key = f"{cls}|{mode}|{E.BINS[b][0]}-{E.BINS[b][1]}"
            z = cells.setdefault(key, {"n": 0, "a8_recovered": 0, "t3_recovered": 0})
            z["n"] += 1
            z["a8_recovered"] += ref["recovered"] == "True"
            z["t3_recovered"] += bool(c["recovered"])
            pairs.append({"jcat": jcat, "cell": key, "a8": ref["recovered"] == "True", "t3": bool(c["recovered"]),
                          "a8_frac": float(ref["frac_depart"]), "t3_frac": c["frac_depart"],
                          "a8_est_km": float(ref["min_dist_launch_day_km"]), "t3_est_km": c["est_km"],
                          "a8_control_km": float(ref["control_min_dist_km"]), "t3_control_km": r["control_km"]})
    for z in cells.values():
        z["a8_colour"] = E.colour(z["n"], z["a8_recovered"])
        z["t3_colour"] = E.colour(z["n"], z["t3_recovered"])
        z["within_one"] = abs(z["a8_recovered"] - z["t3_recovered"]) <= 1
        z["colour_same"] = z["a8_colour"] == z["t3_colour"]
    agree = sum(p["a8"] == p["t3"] for p in pairs)
    ctl = [p for p in pairs if p["cell"].startswith("year|with_srp")]
    ctl_ok = sum(1 for p in ctl if p["t3_control_km"] < E.THRESH_KM)
    d_est = [abs(p["t3_est_km"] - p["a8_est_km"]) for p in pairs
             if np.isfinite(p["t3_est_km"]) and np.isfinite(p["a8_est_km"])]
    passed = (not missing and all(z["within_one"] and z["colour_same"] for z in cells.values())
              and ctl_ok >= 0.95 * len(ctl))
    summary = {"verdict": "T3 PASS" if passed else "T3 FAIL", "cowell_model": os.environ.get("HH_COWELL_MODEL", "a10"), "missing_objects": missing, "cells": cells,
               "sources": {f"{k[0]}|{k[1]}": v for k, v in src.items()},
               "boolean_agreement": f"{agree}/{len(pairs)}", "control_recovered_cowell": f"{ctl_ok}/{len(ctl)}",
               "estimate_launch_day_km_absdiff_median": float(np.median(d_est)) if d_est else None,
               "estimate_launch_day_km_absdiff_p90": float(np.percentile(d_est, 90)) if d_est else None}
    Path(out).mkdir(parents=True, exist_ok=True)
    (Path(out) / "t3_summary.json").write_text(json.dumps(summary, indent=1))
    (Path(out) / "t3_pairs.json").write_text(json.dumps(pairs, indent=1))
    print(json.dumps(summary, indent=1))
    return summary


def cad_proof(out):
    """Method proof: Cowell (gravity only) vs JPL CAD distances for three well-observed NEAs."""
    from hh.integrate import sbdb, cov_clones
    c = _cowell()
    res, ok = [], True
    for des in ("1991 VG", "2014 WX202", "2011 UD21"):
        d = sbdb(des)
        ep, st = cov_clones(d, 0)
        q = urllib.parse.urlencode({"des": des, "date-min": "1957-10-04", "date-max": "2026-12-05", "dist-max": "0.1"})
        cad = json.load(urllib.request.urlopen("https://ssd-api.jpl.nasa.gov/cad.api?" + q, timeout=60))
        for row in cad.get("data", []):
            r = dict(zip(cad["fields"], row))
            jd = float(r["jd"])
            if jd >= ep - 1:
                continue
            dist, t = c.min_dist_near(ep, st[0][0], st[0][1], jd)
            diff = (dist - float(r["dist"])) * 149597870.7
            good = abs(diff) <= 5000.0
            ok &= good
            res.append({"des": des, "cd": r["cd"], "jpl_au": float(r["dist"]), "cowell_au": dist,
                        "diff_km": diff, "dt_min": (t - jd) * 1440, "pass": good})
            print(f"{des:11s} {r['cd']}  JPL {float(r['dist']):.6f}  cowell {dist:.6f}  diff {diff:8.0f} km  "
                  f"{'ok' if good else 'FAIL'}", flush=True)
    Path(out).mkdir(parents=True, exist_ok=True)
    (Path(out) / "cad_proof.json").write_text(json.dumps({"pass": ok, "cowell_model": c.model, "rows": res}, indent=1))
    print(f"CAD method proof ({c.model}):", "PASS" if ok else "FAIL")
    return ok


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--cad", action="store_true")
    ap.add_argument("--list")
    ap.add_argument("--object", type=int)
    ap.add_argument("--combine", nargs="+")
    ap.add_argument("--a8")
    ap.add_argument("--out", default="results/t3")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--part", type=int)
    ap.add_argument("--n-parts", type=int)
    ap.add_argument("--merge", type=int, help="object index whose parts to merge (A11)")
    ap.add_argument("--parts-dirs", nargs="+")
    x = ap.parse_args(argv)
    if x.merge is not None:
        merge_parts(x.merge, x.parts_dirs, x.a8, x.out)
        return
    if x.object is not None and x.part is not None:
        run_part(x.object, x.part, x.n_parts, x.a8, x.out, x.workers)
        return
    if x.cad:
        raise SystemExit(0 if cad_proof(x.out) else 1)
    if x.list:
        print(json.dumps(list(range(len(key_objects(a8_rows(x.list)))))))
        return
    if x.object is not None:
        run_object(x.object, x.a8, x.out, x.workers)
        return
    if x.combine:
        s = combine(x.combine, x.a8, x.out)
        raise SystemExit(0 if s["verdict"] == "T3 PASS" else 1)


if __name__ == "__main__":
    main()
