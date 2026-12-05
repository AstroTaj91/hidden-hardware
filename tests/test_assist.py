"""ASSIST backend tests (PROTOCOL A3). Skipped unless HH_EPH_PLANETS and HH_EPH_ASTEROIDS point to existing files
and the `assist` package imports. These run on GitHub Actions (JPL ephemerides cannot be downloaded in the
workspace); they have NOT been run locally.

Extra env: HH_DE440_SPK = path of de440s.bsp (naif generic_kernels/spk/planets) for the Earth-state check.
The tests set HH_BACKEND=assist themselves (monkeypatch) so the rest of the suite stays on the N-body default.
"""
import json, math, os
from pathlib import Path

import numpy as np
import pytest

from conftest import ROOT

PL, AST = os.environ.get("HH_EPH_PLANETS", ""), os.environ.get("HH_EPH_ASTEROIDS", "")
try:
    import assist  # noqa: F401
    HAVE_ASSIST = True
except Exception:                                   # missing package or a libassist/rebound mismatch
    HAVE_ASSIST = False

AVAILABLE = HAVE_ASSIST and Path(PL).is_file() and Path(AST).is_file()
REQUIRE = os.environ.get("HH_REQUIRE_ASSIST") == "1"      # set on Actions: unavailable ASSIST = failure, not skip
pytestmark = pytest.mark.skipif(not AVAILABLE and not REQUIRE,
                                reason="ASSIST + ephemeris files (HH_EPH_PLANETS, HH_EPH_ASTEROIDS) not available")


def test_assist_available_when_required():
    assert AVAILABLE or not REQUIRE, f"HH_REQUIRE_ASSIST=1 but assist importable={HAVE_ASSIST}, files={PL!r}, {AST!r}"
    if not AVAILABLE:
        pytest.skip("ASSIST not available (not required)")

from hh import integrate as I          # noqa: E402
from hh import envelope as E           # noqa: E402


@pytest.fixture(autouse=True)
def use_assist(monkeypatch):
    if not AVAILABLE:
        pytest.skip("ASSIST not available (not required)") if not REQUIRE else pytest.fail("ASSIST not available")
    monkeypatch.setenv("HH_BACKEND", "assist")
    I.reset_ephem()
    yield
    I.reset_ephem()


def test_assist_earth_state_matches_de440_spk():
    spk_path = os.environ.get("HH_DE440_SPK", "")
    if not Path(spk_path).is_file():
        (pytest.fail if REQUIRE else pytest.skip)("HH_DE440_SPK not set")
    from jplephem.spk import SPK
    k = SPK.open(spk_path)
    eph = I.assist_ephem()
    for jd in (2444000.5, 2451545.0, 2458849.5, 2461000.5):
        p, v = k[0, 3].compute_and_differentiate(jd)
        p2, v2 = k[3, 399].compute_and_differentiate(jd)
        r = (p + p2) / I.AU_KM; vel = (v + v2) / I.AU_KM
        (er, ev), _ = I.earth_sun_state(jd)
        assert np.linalg.norm(er - r) * I.AU_KM < 1.0, jd               # km
        assert np.linalg.norm(ev - vel) * I.AU_KM < 1e-5, jd            # km/day


def test_nongrav_A1_is_radial_beta_gm_over_r2():
    ep = 2459000.5; beta = 1e-3
    (er, ev), (sr, sv) = I.earth_sun_state(ep)
    s = (er + np.array([0.02, 0, 0]) - sr, ev - sv)
    (r_g, v_g), = I.final_states(ep, [s], ep + 1.0)
    (r_s, v_s), = I.final_states(ep, [s], ep + 1.0, [beta])
    dv = v_s - v_g
    r = np.linalg.norm(s[0])
    assert np.linalg.norm(dv) == pytest.approx(beta * I.SUN_GM_AU / r ** 2, rel=0.02)     # au/day gained in 1 day
    assert np.dot(dv, s[0]) / (np.linalg.norm(dv) * r) > 0.999                            # radial, outward


@pytest.mark.slow
@pytest.mark.parametrize("years", [5, 20, 50])
def test_control_recovers_departure_zero_error(years):
    """Exact truth orbit at a discovery epoch `years` after departure, integrated back with sunlight pressure,
    must be within 75,000 km of Earth on launch day. Three seeded objects per horizon; at least 2 must pass."""
    dep = 2459215.5 - 365.25 * years                              # 2021-01-01 minus `years`
    ok = []
    for seed in (1, 2, 3):
        rng = np.random.default_rng([20261205, 77, years, seed])
        ts = E.truth_start(dep, rng)
        ep = dep + E.FINE * round(years * 365.25 / E.FINE)
        r, v = E.forward_state(dep, ts["state"], E.BETA, ep)
        el = E.cart_to_kep(E.eq_to_ecl(r), E.eq_to_ecl(v), ep)
        T, D = E.back_integrate(ep, [E.elements_to_state(el, ep)], dep, True)
        ok.append(E.window_min_km(T, D, dep)[0])
    assert sum(d < E.THRESH_KM for d in ok) >= 2, ok


def _cad_rows(des):
    d = json.loads((ROOT / "data/raw/cad_1957_2026_d0.05_vinf5.json").read_text())
    return [dict(zip(d["fields"], r)) for r in d["data"] if r[0] == des]


@pytest.mark.slow
@pytest.mark.parametrize("des", ["2014 WX202", "2012 EP10"])
def test_assist_reproduces_jpl_cad_within_100_km(des):
    dd = I.sbdb(des)
    ep, st = I.cov_clones(dd, 0)
    rows = [r for r in _cad_rows(des) if float(r["jd"]) < ep - 1]
    assert rows
    wins = [(float(r["jd"]) - 1, float(r["jd"]) + 1) for r in rows]
    T, D, V = I.run_back(ep, st, min(float(r["jd"]) for r in rows) - 3, sample_dt=0.002, windows=wins)
    for r in rows:
        jd = float(r["jd"]); m = (T > jd - 1) & (T < jd + 1)
        ours = D[m, 0].min() * I.AU_KM
        assert abs(ours - float(r["dist"]) * I.AU_KM) < 100.0, (des, r["cd"], ours, float(r["dist"]) * I.AU_KM)
