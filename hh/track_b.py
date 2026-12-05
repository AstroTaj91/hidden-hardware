"""Track B: trace an artificial object with a published orbit (and A/m) back to 1957 with clones and SRP.

Clones are drawn from the published 1-sigma values as independent normals (no correlations: a stated limit).
beta = 7.69e-4 * AMR (AMR in m^2/kg, Find_Orb convention: 4.56e-6 N/m^2 at 1 au over 5.93e-3 m/s^2).
"""
import json, math, sys
from datetime import datetime, timedelta
import numpy as np
from hh.integrate import kep_to_cart, ecl_to_eq, run_back, AU_KM

def jd2s(jd): return (datetime(2000, 1, 1, 12) + timedelta(days=jd - 2451545.0)).strftime("%Y-%m-%d %H:%M")

def run(name, el, sig, amr, amr_sig, ep, n=100, seed=20261205, t_end=2436115.5, dmax=0.02):
    rng = np.random.default_rng(seed)
    S = [el] + [list(rng.normal(el, sig)) for _ in range(n)]
    A = [amr] + list(rng.normal(amr, amr_sig, n))
    st = []
    for a, e, i, om, w, M in S:
        r, v = kep_to_cart(a, e, math.radians(i), math.radians(om), math.radians(w), math.radians(M))
        st.append((ecl_to_eq(r), ecl_to_eq(v)))
    T, D, V = run_back(ep, st, t_end, sample_dt=0.05, windows=[(t_end, ep)], betas=[7.69e-4 * x for x in A])
    out = []
    for c in range(D.shape[1]):
        d = D[:, c]
        k = np.where((d[1:-1] < d[:-2]) & (d[1:-1] < d[2:]) & (d[1:-1] < dmax))[0] + 1
        out.append([(float(T[j]), float(d[j] * AU_KM), float(V[j, c] * AU_KM / 86400)) for j in k])
    return out

if __name__ == "__main__":
    # Gray pseudo-MPEC (2020 Feb 11): epoch 2018 Jan 19.0 TT, J2000 ecliptic
    el = [1.029147132, 0.02933445, 0.122007, 347.610893, 110.815416, 19.215145973]
    sig = [2.1e-6, 8.09e-7, 1.0e-5, 9.0e-4, 1.3e-3, 5.0e-4]
    res = run("2018 AV2", el, sig, 0.014483, 0.000901, 2458137.5)
    nom = res[0]
    print("nominal approaches < 0.02 au:")
    for t, d, v in nom[::-1]: print(f"  {jd2s(t)}  {d:12.0f} km  v_rel {v:.2f} km/s")
    # per decade: fraction of clones with any approach under 0.003 au
    ys = {}
    for c in res[1:]:
        for t, d, v in c:
            if d < 0.003 * AU_KM:
                y = jd2s(t)[:4]; ys.setdefault(y, set()).add(id(c))
    print("years with approaches < 0.003 au, clones (of 100):", {y: len(s) for y, s in sorted(ys.items())})
    json.dump({"nominal": nom, "clones": res[1:]}, open("results/trackB_2018AV2.json", "w"))
