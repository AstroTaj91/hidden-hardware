"""Plumbing check: reproduce JPL CAD close approaches with our integrator (nominal orbits)."""
import json, sys, urllib.parse, urllib.request
import numpy as np
from hh.integrate import sbdb, cov_clones, run_back, AU_KM

def cad(des, dmin="1957-10-04"):
    q = urllib.parse.urlencode({"des": des, "date-min": dmin, "date-max": "2026-12-05", "dist-max": "0.1"})
    d = json.load(urllib.request.urlopen("https://ssd-api.jpl.nasa.gov/cad.api?" + q))
    F = d["fields"]; return [dict(zip(F, r)) for r in d.get("data", [])]

for des in sys.argv[1:]:
    d = sbdb(des); ep, st = cov_clones(d, 0)
    rows = [r for r in cad(des) if float(r["jd"]) < ep - 1]
    if not rows: print(des, "no approaches before epoch", ep); continue
    wins = [(float(r["jd"]) - 1, float(r["jd"]) + 1) for r in rows]
    T, D, V = run_back(ep, st, min(float(r["jd"]) for r in rows) - 3, sample_dt=0.002, windows=wins)
    for r in rows:
        jd = float(r["jd"]); m = (T > jd - 1) & (T < jd + 1)
        k = np.argmin(D[m, 0]); t, dd = T[m][k], D[m, 0][k]
        print(f"{des:11s} {r['cd']}  JPL {float(r['dist']):.6f} au  ours {dd:.6f} au  "
              f"diff {(dd-float(r['dist']))*AU_KM:8.0f} km  dt {(t-jd)*1440:6.1f} min  (JPL 3sig t {r['t_sigma_f']})")
