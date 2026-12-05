"""Independent audit of Mission 11 (Hidden Hardware) code. Offline: uses data/raw and results/ only.

Tests named test_DEFECT_* are expected to FAIL on the code as audited; each failure proves a defect.
Tests named test_CLAIM_* check a statement in MISSION.md section 13; a failure means the statement does not hold.
Tests named test_CHECK_* are independent numeric checks that should PASS (regression guards).
Note: compare JDs with abs= tolerances; pytest.approx's default rel=1e-6 is about 2.4 days at JD 2.4e6.
Run: python -m pytest tests/test_audit.py -p no:cacheprovider   (skip slow: -m "not slow"; total ~20 s on 2 CPUs)
"""
import csv, json, math
from datetime import datetime, timezone

import numpy as np
import pytest
import rebound

from conftest import ROOT
from hh import integrate as I
from hh import t1_screen as t1

JD_UNIX = 2440587.5


def jd_utc(y, mo, d, h=0, mi=0, s=0):
    return datetime(y, mo, d, h, mi, s, tzinfo=timezone.utc).timestamp() / 86400 + JD_UNIX


# Published launch times (UTC): Voyager 1 1977-09-05 12:56:01; ExoMars 2016 (Proton/Briz-M) 2016-03-14 09:31:42;
# DART (Falcon 9) 2021-11-24 06:21:02; Lucy (Atlas V/Centaur) 2021-10-16 09:34:02; Falcon Heavy 2018-02-06 20:45:00.
LAUNCH = {"2012 EP10": jd_utc(1977, 9, 5, 12, 56, 1), "2016 FZ13": jd_utc(2016, 3, 14, 9, 31, 42),
          "2021 WR4": jd_utc(2021, 11, 24, 6, 21, 2)}
LUCY = jd_utc(2021, 10, 16, 9, 34, 2)
FALCON_HEAVY = jd_utc(2018, 2, 6, 20, 45, 0)


def mpec(key):
    el = json.loads((ROOT / "data/method_proof_elements.json").read_text())
    return next(v for k, v in el.items() if k.startswith(key))


def nominal_track(a, e, i, node, peri, M, ep, t0, t1_, dt):
    r, v = I.kep_to_cart(a, e, math.radians(i), math.radians(node), math.radians(peri), math.radians(M))
    return I.run_back(ep, [(I.ecl_to_eq(r), I.ecl_to_eq(v))], t0, sample_dt=dt, windows=[(t0, t1_)])


# ---------------------------------------------------------------- (1) scientific integrity: time scales / dates

def test_DEFECT_gcat_day_depends_on_local_timezone(tz):
    """gcat_day uses naive datetime.timestamp(), i.e. LOCAL time. GCAT dates are UTC.
    Under the workspace zone (Asia/Ho_Chi_Minh, +07) every departure JD is 7 h early."""
    tz("UTC")
    utc = t1.gcat_day("2016 Mar 19 0428")
    tz("Asia/Ho_Chi_Minh")
    local = t1.gcat_day("2016 Mar 19 0428")
    assert utc == pytest.approx(jd_utc(2016, 3, 19), abs=1e-6)
    assert local == pytest.approx(utc, abs=1e-6), f"off by {(local - utc) * 24:+.2f} h under +07"


def test_DEFECT_t1_matched_set_changes_with_timezone(tz):
    """The T1 screen's matched-object set (a MISSION.md number) changes with the machine's time zone."""
    out = {}
    for name in ("Asia/Ho_Chi_Minh", "UTC"):
        tz(name)
        apps = t1.load_approaches()
        dj = np.array([d["jd"] for d in t1.load_departures()])
        out[name] = {apps[i]["des"] for i, _ in t1.match(apps, dj)}
    assert out["Asia/Ho_Chi_Minh"] == out["UTC"], f"only under +07: {out['Asia/Ho_Chi_Minh'] - out['UTC']}"


def test_DEFECT_saved_t1_dt_days_are_shifted_7h():
    """results/t1_matches.csv: 2016 FZ13 CA 2016-03-23 03:54 TDB minus SDate 2016 Mar 19 (0h UTC) = 4.16 d."""
    rows = list(csv.DictReader(open(ROOT / "results/t1_matches.csv")))
    r = next(x for x in rows if x["des"] == "2016 FZ13" and x["dep_name"].startswith("Briz-M"))
    expect = (jd_utc(2016, 3, 23, 3, 54) + 69.18 / 86400) - jd_utc(2016, 3, 19)
    assert float(r["dt_days"]) == pytest.approx(expect, abs=0.02)


def test_DEFECT_t2_saved_launch_jd_is_7h_early():
    """results/t2_departure.json launch_jd values are 7.00 h before the published UTC launch times."""
    saved = {r["des"]: r for r in json.loads((ROOT / "results/t2_departure.json").read_text())}
    off = {d: (saved[d]["launch_jd"] - LAUNCH[d]) * 24 for d in LAUNCH}
    assert all(abs(h) < 0.25 for h in off.values()), f"offsets (h): {off}"


def test_DEFECT_departure_epoch_not_per_object_sdate(tz):
    """PROTOCOL A1: one epoch per object = SDate when it parses to a day, else LDate.
    load_departures applies the fallback per ROW then takes the min, so a later-phase row with a month-only
    SDate ('1979 Apr', after Jupiter) injects LDate. Voyager 1 IRIS dust cover and Star 37E have SDate
    1977 Sep 7 0610 but get LDate 1977 Sep 5 (and the stored 'sdate' field shows '1979 Apr')."""
    tz("UTC")
    deps = {d["jcat"]: d for d in t1.load_departures()}
    for jcat in ("D00580", "D00579"):
        assert deps[jcat]["jd"] == pytest.approx(jd_utc(1977, 9, 7), abs=1e-6), (jcat, deps[jcat]["sdate"], deps[jcat]["jd"])


def test_DEFECT_match_window_upper_bound_not_inclusive():
    """PROTOCOL A1 rule 2: match if |t_CA - t_dep| <= W. searchsorted(side='left') on both ends includes
    t_dep = t_CA - W but excludes t_dep = t_CA + W."""
    app = [{"des": "X", "jd": 2450000.5, "dist_min": 0.001, "tsig": 0.0}]
    lower = t1.match(app, np.array([2450000.5 - 5.0]))
    upper = t1.match(app, np.array([2450000.5 + 5.0]))
    assert len(lower) == 1
    assert len(upper) == 1


# ---------------------------------------------------------------- (1)/(2) backward runs, grid edges, departure test

def test_DEFECT_run_back_silently_drops_window_after_epoch():
    """run_back only integrates backwards; window parts later than the epoch are dropped without warning.
    2021 WR4: covariance epoch 2021 Nov 30.0, but JPL's CA is 2021 Dec 1 13:06 TDB, inside the T2 window."""
    d = I.sbdb("2021 WR4")
    ep, st = I.cov_clones(d, 0)
    T, D, V = I.run_back(ep, st, ep - 1, sample_dt=0.05, windows=[(ep - 1, ep + 3)])
    assert T.max() >= ep + 2, f"latest sample {T.max() - ep:+.2f} d from epoch"


def test_DEFECT_t2_reports_window_edge_as_close_approach():
    """t2_departure.test() takes argmin over the window without checking for a local minimum.
    For 2021 WR4 the reported 'nominal_ca' is the first grid point (epoch - 0.01 d, 741,700 km),
    not JPL's CA (2021 Dec 1 13:06, 430,124 km)."""
    from hh.t2_departure import test
    r = test("2021 WR4", LAUNCH["2021 WR4"], n=2)
    cad_km = 0.00287519807425465 * I.AU_KM
    assert abs(r["nominal_ca_jd"] - r["cov_epoch"]) > 0.05, "CA is the grid edge at the epoch"
    assert r["nominal_ca_km"] == pytest.approx(cad_km, rel=0.05)


def test_DEFECT_approaches_misses_minimum_at_first_sample(monkeypatch):
    """approaches() scans k = 1..N-2, so a minimum at the first sample (next to the epoch, e.g. the discovery
    close approach) or at the last sample is never reported."""
    import hh.approaches as A
    T = 2459000.5 - 0.05 * np.arange(1, 101)
    D = (0.001 + 1e-4 * np.arange(100))[:, None]          # closest at the first sample, receding into the past
    monkeypatch.setattr(A, "run_back", lambda *a, **k: (T, D, np.full_like(D, 1e-3)))
    out = A.approaches(1.0, 0.1, 1.0, 0.0, 0.0, 0.0, 2459000.5)
    assert len(out) == 1


@pytest.mark.xfail(strict=True, reason="Known limit, not a code defect: the 1-day-arc MPEC orbit of 2022 UQ1 does not reach Earth on launch day; MISSION.md now records this as a FAIL (claim corrected 5 Dec)")
def test_CLAIM_departure_criterion_recovers_known_stage_2022UQ1():
    """The T2 criterion that KILLED the three candidates (min distance on launch day < 75,000 km) must
    accept a known stage, or a kill means nothing. 2022 UQ1 (Lucy Centaur), MPEC orbit: the nominal track's
    closest pass is 05:28 TDB, ~4 h BEFORE launch, at 478,700 km; 485,000 km at launch. MISSION calls this a PASS."""
    T, D, V = nominal_track(*mpec("2022 UQ1"), LUCY - 1, LUCY + 2, 0.002)
    m = (T >= LUCY) & (T <= LUCY + 1)
    assert D[m, 0].min() < 0.0005, f"{D[m, 0].min() * I.AU_KM:,.0f} km on launch day"


def test_CHECK_departure_criterion_recovers_2018CN41():
    T, D, V = nominal_track(*mpec("2018 CN41"), FALCON_HEAVY - 1, FALCON_HEAVY + 2, 0.0005)
    m = (T >= FALCON_HEAVY) & (T <= FALCON_HEAVY + 1)
    k = np.argmin(D[m, 0])
    assert D[m, 0][k] * I.AU_KM < 10000                 # 7,016 km at 2018-02-07 02:33 TDB
    assert 0.2 < T[m][k] - FALCON_HEAVY < 0.3           # 5.8 h after launch (third burn)


@pytest.mark.slow
def test_CHECK_t2_kills_hold_with_true_launch_times():
    """Re-run of T2 with correct UTC launch times: still no clone within 75,000 km (closest 1.52, 2.93,
    2.47 million km instead of the reported 1.6, 3.0, 2.6)."""
    from hh.t2_departure import test
    for des, L in LAUNCH.items():
        r = test(des, L, n=100 if des == "2012 EP10" else 300)
        assert r["frac_depart"] == 0.0 and r["dmin_launch_day_km_pct"][0] > 1.0e6


# ---------------------------------------------------------------- run-log claims (MISSION.md section 13)

@pytest.mark.xfail(strict=True, reason="Claim corrected in MISSION.md: 2011 UD21 1978/1979 passes differ from JPL by 5,254/2,376 km (no asteroid perturbers or relativity, DE421 vs DE441), well inside JPL's own 3-sigma uncertainty for those passes")
def test_CLAIM_integrator_reproduces_cad_within_500km():
    """'reproduces JPL's close-approach distances to within about 500 km and 3 minutes for 2011 UD21,
    2012 EP10, 2014 WX202 ... back to 1977'. Same orbit solutions as CAD (orbit_id 15/10/10). 2011 UD21 misses
    by 5,254 km (1978 May 20) and 2,376 km (1979 Oct 9). Times do hold (<= 2 min)."""
    cad = json.loads((ROOT / "data/raw/cad_1957_2026_d0.05_vinf5.json").read_text())
    rows = [dict(zip(cad["fields"], r)) for r in cad["data"]]
    worst = {}
    for des in ("2011 UD21", "2012 EP10", "2014 WX202"):
        ep, st = I.cov_clones(I.sbdb(des), 0)
        rr = [r for r in rows if r["des"] == des and float(r["jd"]) < ep - 1]
        T, D, _ = I.run_back(ep, st, min(float(r["jd"]) for r in rr) - 3, sample_dt=0.002,
                             windows=[(float(r["jd"]) - 1, float(r["jd"]) + 1) for r in rr])
        for r in rr:
            jd = float(r["jd"]); m = (T > jd - 1) & (T < jd + 1); k = np.argmin(D[m, 0])
            assert abs(T[m][k] - jd) * 1440 < 3.0
            worst[(des, r["cd"])] = abs(D[m, 0][k] - float(r["dist"])) * I.AU_KM
    bad = {k: round(v) for k, v in worst.items() if v > 1000}
    assert not bad, f"misses > 1000 km: {bad}"


def test_CHECK_t1_saved_outputs_reproduce_under_plus7(tz):
    tz("Asia/Ho_Chi_Minh")
    deps = t1.load_departures(); apps = t1.load_approaches()
    objs = {apps[i]["des"] for i, _ in t1.match(apps, np.array([d["jd"] for d in deps]))}
    saved = json.loads((ROOT / "results/t1_null.json").read_text())
    assert (len(deps), len(apps), sum(a["dist_min"] <= 0.003 for a in apps), len(objs)) == \
           (saved["n_departures"], saved["n_approaches"], saved["n_departure_like"], saved["matched_objects"])


def test_CHECK_protocol_inputs():
    cad = json.loads((ROOT / "data/raw/cad_1957_2026_d0.05_vinf5.json").read_text())
    rows = [dict(zip(cad["fields"], r)) for r in cad["data"]]
    assert max(float(r["v_inf"]) for r in rows) <= 5 and max(float(r["dist"]) for r in rows) <= 0.05
    assert all(t1.tsigma_days(r["t_sigma_f"]) < 10 for r in rows)   # every t_sigma_f parses


# ---------------------------------------------------------------- independent numeric checks (should pass)

def test_CHECK_kep_to_cart_matches_rebound():
    sim = rebound.Simulation(); sim.add(m=I.GM)
    for a, e, i, om, w, M in [(1.04, 0.117, 0.018, 6.07, 1.84, 2.62), (2.7, 0.6, 0.9, 1.0, 4.0, 5.5)]:
        sim.add(m=0, a=a, e=e, inc=i, Omega=om, omega=w, M=M, primary=sim.particles[0])
        p = sim.particles[-1]
        r, v = I.kep_to_cart(a, e, i, om, w, M)
        assert np.allclose(r, p.xyz, atol=1e-12) and np.allclose(v, p.vxyz, atol=1e-14)


def test_CHECK_ecliptic_to_equatorial_sign():
    """Earth's heliocentric position rotated back to the ecliptic must lie in the ecliptic (|z| < 1e-4 au)."""
    re_, _ = I.body_state("Earth", 2451545.0); rs, _ = I.body_state("Sun", 2451545.0)
    h = re_ - rs
    c, s = math.cos(I.EPS), math.sin(I.EPS)
    z_ecl = -s * h[1] + c * h[2]
    assert abs(z_ecl) < 1e-4
    assert np.allclose(I.ecl_to_eq([0, 1, 0]), [0, c, s])


def test_CHECK_earth_index_units_and_drift():
    """Particle 3 is Earth; GM units are au^3/d^2 with G=1; Earth stays within 10,000 km of DE421 over
    54 years of backward N-body (measured 2,765 km; Moon-geocentric 1,245 km)."""
    assert [b[0] for b in I.BODIES].index("Earth") == 3
    assert I.BODIES[0][1] * I.GM_UNIT == pytest.approx(I.GM, rel=1e-9)
    ep, t_end = 2459000.5, 2439388.5
    sim = rebound.Simulation(); sim.integrator = "ias15"; sim.t = ep
    for name, gm, _ in I.BODIES:
        r, v = I.body_state(name, ep); sim.add(m=gm * I.GM_UNIT, x=r[0], y=r[1], z=r[2], vx=v[0], vy=v[1], vz=v[2])
    sim.dt = -0.5; sim.integrate(t_end, exact_finish_time=1)
    r, _ = I.body_state("Earth", t_end); p = sim.particles[3]
    assert np.linalg.norm(np.array(p.xyz) - r) * I.AU_KM < 1.0e4


def test_CHECK_covariance_mapping():
    d = I.sbdb("2012 EP10"); c = d["orbit"]["covariance"]
    assert c["labels"][:6] == ["e", "q", "tp", "node", "peri", "i"]
    C = np.array(c["data"], float)
    assert np.allclose(C, C.T) and np.linalg.eigvalsh(C).min() > -1e-20
    ep, st = I.cov_clones(d, 0)
    assert ep == float(c["epoch"])
    # nominal clone reproduces JPL's 1977 CA (CAD 1,319,379 km, 1977-09-13 14:28 TDB)
    T, D, _ = I.run_back(ep, st, 2443399.0, sample_dt=0.002, windows=[(2443399.6, 2443400.6)])
    m = (T > 2443399.6) & (T < 2443400.6); k = np.argmin(D[m, 0])
    assert abs(D[m, 0][k] * I.AU_KM - 1319379) < 500 and abs(T[m][k] - 2443400.1028) * 1440 < 3
