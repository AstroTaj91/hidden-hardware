"""Offline plumbing test of the ASSIST backend in hh/integrate.py using a FAKE `assist` module (Sun-only gravity
from DE421, radial sunlight pressure from particle_params). It checks the calling sequence, shapes, signs, units
of A1 and the forward/backward round trip. It does NOT test ASSIST itself (see tests/test_assist.py, Actions only).
"""
import sys
from types import ModuleType, SimpleNamespace

import numpy as np
import pytest
import rebound

from hh import integrate as I

JD_REF = 2451545.0


def _pv(p):
    return SimpleNamespace(x=p[0][0], y=p[0][1], z=p[0][2], vx=p[1][0], vy=p[1][1], vz=p[1][2])


class FakeEphem:
    jd_ref = JD_REF

    def __init__(self, planets, asteroids):
        self.paths = (planets, asteroids)

    def get_particle(self, name, t):
        return _pv(I.body_state(name, t + JD_REF))


class FakeExtras:
    def __init__(self, sim, ephem):
        self.sim, self.ephem = sim, ephem
        self.forces = []; self.particle_params = None
        self.alpha = self.nk = self.nm = self.nn = self.r0 = None
        sim.G = 1.0; sim.gravity = "none"
        ex = self

        def force(rs):
            s = rs.contents; t = s.t
            sun = ephem.get_particle("Sun", t)
            for k in range(s.N):
                p = s.particles[k]
                d = np.array([p.x - sun.x, p.y - sun.y, p.z - sun.z]); r = np.linalg.norm(d)
                a = -I.SUN_GM_AU / r ** 3 * d
                if "NON_GRAVITATIONAL" in ex.forces:
                    assert (ex.alpha, ex.nk, ex.nm, ex.nn, ex.r0) == (1.0, 0.0, 2.0, 0.0, 1.0)
                    A1 = ex.particle_params[3 * k]
                    a += A1 / r ** 2 * d / r
                p.ax += a[0]; p.ay += a[1]; p.az += a[2]
        self._cb = force
        sim.additional_forces = force
        sim.force_is_velocity_dependent = 0
        sim.integrator = "ias15"

    def integrate_or_interpolate(self, t):
        self.sim.integrate(t, exact_finish_time=1)


@pytest.fixture
def fake_assist(monkeypatch):
    mod = ModuleType("assist"); mod.Ephem = FakeEphem; mod.Extras = FakeExtras
    monkeypatch.setitem(sys.modules, "assist", mod)
    monkeypatch.setenv("HH_BACKEND", "assist")
    monkeypatch.setenv("HH_EPH_PLANETS", "fake.440"); monkeypatch.setenv("HH_EPH_ASTEROIDS", "fake.bsp")
    I.reset_ephem()
    yield
    I.reset_ephem()


def _state(jd):
    (er, ev), (sr, sv) = I.body_state("Earth", jd), I.body_state("Sun", jd)
    return er + np.array([0.01, 0.0, 0.0]) - sr, ev + np.array([0.0, 0.0002, 0.0]) - sv


def test_default_backend_is_nbody(monkeypatch):
    monkeypatch.delenv("HH_BACKEND", raising=False)
    assert I.backend() == "nbody"
    with pytest.raises(RuntimeError):
        I.final_states(2458000.5, [_state(2458000.5)], 2458001.5)


def test_assist_dispatch_shapes_and_roundtrip(fake_assist):
    ep = 2458000.5
    st = [_state(ep), _state(ep)]
    grid = [ep - 1.0, ep - 2.0, ep - 3.0]
    T, D, V = I._integrate(ep, st, grid)
    assert T.shape == (3,) and D.shape == (3, 2) and V.shape == (3, 2)
    assert np.all(D > 0) and np.allclose(D[:, 0], D[:, 1])
    # forward then backward returns to the start
    (r1, v1), = I.final_states(ep, [st[0]], ep + 200.0)
    (r0, v0), = I.final_states(ep + 200.0, [(r1, v1)], ep)
    assert np.abs(r0 - st[0][0]).max() < 1e-9 and np.abs(v0 - st[0][1]).max() < 1e-11
    # run_back works through the dispatch
    T2, D2, V2 = I.run_back(ep, st, ep - 5.0, sample_dt=0.5, windows=[(ep - 5.0, ep - 3.0)])
    assert D2.shape[1] == 2 and T2[0] < ep and T2[-1] == pytest.approx(ep - 5.0, abs=1e-9)


def test_assist_sunlight_pressure_is_radial_outward_with_A1_beta_gm(fake_assist):
    ep = 2458000.5; beta = 1e-3
    s = _state(ep)
    (r_g, v_g), = I.final_states(ep, [s], ep + 1.0)
    (r_s, v_s), = I.final_states(ep, [s], ep + 1.0, [beta])
    dv = v_s - v_g
    rhat = s[0] / np.linalg.norm(s[0])
    expect = beta * I.SUN_GM_AU / np.linalg.norm(s[0]) ** 2 * 1.0
    assert np.dot(dv, rhat) > 0
    assert np.linalg.norm(dv) == pytest.approx(expect, rel=0.02)
    assert np.dot(dv, rhat) / np.linalg.norm(dv) > 0.999
    with pytest.raises(ValueError):
        I._integrate(ep, [s, s], [ep + 1.0], [beta])


def test_earth_sun_state_follows_backend(fake_assist):
    (er, ev), (sr, sv) = I.earth_sun_state(2458000.5)
    e2, s2 = I.body_state("Earth", 2458000.5), I.body_state("Sun", 2458000.5)
    assert np.abs(er - e2[0]).max() < 1e-12 and np.abs(sr - s2[0]).max() < 1e-12
