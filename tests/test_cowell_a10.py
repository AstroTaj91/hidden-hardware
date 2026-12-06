"""PROTOCOL A10: Cowell upgrade (16 asteroids + Earth J2)."""
import math, os
import numpy as np
import pytest
from hh import cowell as C


def test_j2_matches_potential_gradient():
    # J2 part of the potential energy per unit mass: U = +GM/r * J2 (R/r)^2 * P2(z/r); a = -grad U
    gm, j2, re = 1e-9, 1.08e-3, 4e-5
    def U(p):
        x, y, z = p; r = math.sqrt(x*x + y*y + z*z)
        return gm / r * j2 * (re / r) ** 2 * 0.5 * (3 * (z / r) ** 2 - 1)
    p = np.array([3e-4, -2e-4, 1.5e-4]); h = 1e-10
    grad = np.array([(U(p + h*e) - U(p - h*e)) / (2*h) for e in np.eye(3)])
    a = C.j2_accel(p, gm=gm, j2=j2, re=re)
    assert np.allclose(a, -grad, rtol=1e-5)


def test_ast_gm_table():
    assert len(C.AST_GM) == 16
    ceres_km3s2 = C.AST_GM[2000001] * C.AU_KM ** 3 / C.DAY_S ** 2
    assert 62.0 < ceres_km3s2 < 63.5


def test_unknown_model_rejected(tmp_path):
    with pytest.raises(ValueError):
        C.Cowell(bsp="/nonexistent", model="x")


@pytest.mark.skipif(not (os.path.exists(os.environ.get("HH_DE440_SPK", "eph/de440s.bsp"))
                         and os.path.exists(os.environ.get("HH_EPH_ASTEROIDS", "eph/sb441-n16.bsp"))),
                    reason="needs de440s.bsp and sb441-n16.bsp")
def test_a10_adds_small_acceleration():
    a9, a10 = C.Cowell(model="a9"), C.Cowell(model="a10")
    jd = 2451545.0
    sr, _ = a9.sun_state(jd)
    y = np.concatenate([sr + np.array([1.0, 0.2, 0.05]), np.zeros(3)])
    d = a10.rhs(jd, y, 0.0)[3:] - a9.rhs(jd, y, 0.0)[3:]
    assert 0 < np.linalg.norm(d) < 1e-9
