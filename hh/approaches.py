"""List an orbit's past Earth close approaches (local minima of geocentric distance) back to 1957.

Input: MPC-style heliocentric ecliptic J2000 elements (a, e, i, node, peri, M at epoch JD TT~TDB).
Used for the method proof on deleted artificial objects whose orbits exist only in MPECs.
"""
import math
import numpy as np
from hh.integrate import kep_to_cart, ecl_to_eq, run_back, AU_KM

def approaches(a, e, i, node, peri, M, ep, t_end=2436115.5, dmax=0.05, step=0.05):
    r, v = kep_to_cart(a, e, math.radians(i), math.radians(node), math.radians(peri), math.radians(M))
    st = [(ecl_to_eq(r), ecl_to_eq(v))]
    T, D, V = run_back(ep, st, t_end, sample_dt=step, windows=[(t_end, ep)])
    d, vv = D[:, 0], V[:, 0]
    out = []
    for k in range(len(d)):          # edges count too (e.g. a discovery pass right next to the epoch)
        lo = d[k - 1] if k > 0 else np.inf
        hi = d[k + 1] if k < len(d) - 1 else np.inf
        if d[k] < lo and d[k] < hi and d[k] < dmax:
            out.append((T[k], d[k], vv[k] * AU_KM / 86400.0))
    return out

if __name__ == "__main__":
    import json, sys
    from datetime import datetime, timedelta
    cases = json.load(open(sys.argv[1]))
    res = {}
    for name, el in cases.items():
        A = approaches(*el)
        res[name] = [{"jd": t, "date": (datetime(2000, 1, 1, 12) + timedelta(days=t - 2451545.0)).strftime("%Y-%m-%d %H:%M"),
                      "dist_km": dd * AU_KM, "v_rel_kms": vr} for t, dd, vr in A]
        print(name)
        for x in res[name][::-1][:12]:
            print(f"   {x['date']}  {x['dist_km']:12.0f} km  v_rel {x['v_rel_kms']:.2f} km/s")
    json.dump(res, open(sys.argv[2] if len(sys.argv) > 2 else "results/method_proof_approaches.json", "w"), indent=1)
