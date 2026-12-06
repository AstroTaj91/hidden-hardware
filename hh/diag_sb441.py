"""Map sb441-n16.bsp segments (via jplephem) to ASSIST's ephemeris particles and their GMs, for the A10 Cowell upgrade."""
import os
import numpy as np
from jplephem.spk import SPK
import assist

AU = 149597870.7
k = SPK.open(os.environ["HH_EPH_ASTEROIDS"])
print("COMMENTS:", k.comments().replace("\n", " | "))
de = SPK.open(os.environ["HH_DE440_SPK"])
jd = 2451545.0
sun_ssb = de[0, 10].compute(jd)
eph = assist.Ephem(os.environ["HH_EPH_PLANETS"], os.environ["HH_EPH_ASTEROIDS"])
t = jd - eph.jd_ref
parts = {}
for i in range(40):
    try:
        p = eph.get_particle(i, t)
    except Exception:
        break
    parts[i] = (np.array([p.x, p.y, p.z]), p.m)
for seg in k.segments:
    if not (seg.start_jd <= jd <= seg.end_jd):
        continue
    r = np.asarray(seg.compute(jd))[:3] / AU
    rb = r + (sun_ssb / AU if seg.center == 10 else 0)
    best = min(parts, key=lambda i: np.linalg.norm(parts[i][0] - rb))
    print(f"seg center {seg.center} target {seg.target} type {seg.data_type} -> assist idx {best} "
          f"dpos {np.linalg.norm(parts[best][0]-rb)*AU:.3f} km  GM(au3/d2) {parts[best][1]:.15e}")
print("assist particle GMs:", {i: f"{m:.6e}" for i, (_, m) in parts.items()})
