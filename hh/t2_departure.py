"""T2-lite departure test: did the object leave the Earth near a given launch?

For the nominal orbit and N covariance clones, integrate back through [L-2, L+12] days (L = launch, JD UTC
~ TDB to within a minute) and record each clone's minimum geocentric distance in [L, L+1 d].
A clone 'departs' if that minimum is under 0.0005 au (75,000 km).
"""
import json, sys
import numpy as np
from hh.integrate import sbdb, cov_clones, run_back, AU_KM

def test(des, launch_jd, n=300, seed=20261205):
    d = sbdb(des); ep, st = cov_clones(d, n, seed)
    T, D, V = run_back(ep, st, launch_jd - 2, sample_dt=0.01, windows=[(launch_jd - 2, launch_jd + 12)])
    m = (T >= launch_jd) & (T <= launch_jd + 1)
    dmin = D[m].min(axis=0)
    w = (T >= launch_jd - 2) & (T <= launch_jd + 12)
    Tw, Dw = T[w], D[w]
    # nearest local minimum of geocentric distance (not a window edge); edges flagged
    k = Dw.argmin(axis=0)
    edge = (k == 0) | (k == len(Tw) - 1)
    tca = Tw[k]
    return {"des": des, "launch_jd": launch_jd, "clones": n, "cov_epoch": ep,
            "nominal_min_dist_launch_day_km": float(dmin[0] * AU_KM),
            "frac_depart": float((dmin[1:] < 0.0005).mean()),
            "dmin_launch_day_km_pct": [float(x * AU_KM) for x in np.percentile(dmin[1:], [0, 5, 50, 95])],
            "nominal_ca_jd": float(tca[0]), "nominal_ca_km": float(Dw[k[0], 0] * AU_KM),
            "nominal_ca_at_window_edge": bool(edge[0]),
            "ca_minus_launch_days_pct": [float(x) for x in np.percentile(tca[1:] - launch_jd, [5, 50, 95])]}

if __name__ == "__main__":
    out = [test(a, float(b)) for a, b in zip(sys.argv[1::2], sys.argv[2::2])]
    print(json.dumps(out, indent=1))
    json.dump(out, open("results/t2_departure.json", "w"), indent=1)
