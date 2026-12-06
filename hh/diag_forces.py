"""Diagnostic for PROTOCOL A9's VOID method proof (6 Dec): which ASSIST force, left out, moves
1991 VG's pre-epoch JPL close approaches the way the Cowell integrator does?
Runs ASSIST with the full force list, then with each force removed in turn. Method-proof data only
(JPL CAD for three NEAs); touches no envelope object."""
import json, sys, urllib.parse, urllib.request
import numpy as np
import hh.integrate as I


def cad(des, dmin="1957-10-04"):
    q = urllib.parse.urlencode({"des": des, "date-min": dmin, "date-max": "2026-12-05", "dist-max": "0.1"})
    d = json.load(urllib.request.urlopen("https://ssd-api.jpl.nasa.gov/cad.api?" + q, timeout=60))
    return [dict(zip(d["fields"], r)) for r in d.get("data", [])]

FULL = list(I._ASSIST_FORCES)
VARIANTS = [("full", FULL)] + [("no " + f, [g for g in FULL if g != f]) for f in FULL if f not in ("SUN", "PLANETS")]

for des in (sys.argv[1:] or ["1991 VG", "2014 WX202", "2011 UD21"]):
    d = I.sbdb(des); ep, st = I.cov_clones(d, 0)
    rows = [r for r in cad(des) if float(r["jd"]) < ep - 1]
    if not rows:
        print(f"== {des}: no approaches before epoch"); continue
    wins = [(float(r["jd"]) - 1, float(r["jd"]) + 1) for r in rows]
    print(f"== {des}: epoch JD {ep}, {len(rows)} approaches before epoch", flush=True)
    for name, forces in VARIANTS:
        I._ASSIST_FORCES = forces
        T, D, V = I.run_back(ep, st, min(float(r["jd"]) for r in rows) - 3, sample_dt=0.002, windows=wins)
        out = []
        for r in rows:
            jd = float(r["jd"]); m = (T > jd - 1) & (T < jd + 1)
            out.append(f"{r['cd'][:11]} {(D[m, 0].min() - float(r['dist'])) * I.AU_KM:+9.0f}")
        print(f"{name:20s} | " + " | ".join(out), flush=True)
    I._ASSIST_FORCES = FULL
