"""A clone passing through Earth's centre must not hang the integrator (IAS15 step floor, PROTOCOL A5 note)."""
import time
import numpy as np
import hh.integrate as I


def test_dive_through_earth_finishes_quickly():
    jd = 2459000.5
    er, ev = I.body_state("Earth", jd)
    sr, sv = I.body_state("Sun", jd)
    # 50,000 km from Earth, heading straight at its centre at 5 km/s (heliocentric state)
    u = np.array([1.0, 0.0, 0.0])
    r = er + u * 50000 / I.AU_KM - sr
    v = ev - u * 5.0 * 86400 / I.AU_KM - sv
    t0 = time.time()
    T, D, V = I.run_back(jd + 0.5, [(r, v)], jd, sample_dt=0.01, windows=[(jd, jd + 0.5)])
    assert time.time() - t0 < 60
    assert np.all(np.isfinite(D))
