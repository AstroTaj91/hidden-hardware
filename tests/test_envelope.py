"""Tests for hh/envelope.py (PROTOCOL A2 envelope test). Offline: use data/raw and the local DE421 file.

Run: python -m pytest tests/test_envelope.py -p no:cacheprovider   (slow ones: -m "not slow" to skip)
Notes: JDs are compared with abs= tolerances (pytest.approx's default rel=1e-6 is ~2.4 d at JD 2.4e6);
the shell runs at +07, so nothing here uses naive datetime.timestamp().
"""
import json, math
from datetime import datetime, timezone

import numpy as np
import pytest

from conftest import ROOT
from hh import envelope as E
from hh import integrate as I
from hh.t1_screen import load_departures

DEPS = load_departures()
BY_JCAT = {d["jcat"]: (g, d) for g, d in enumerate(DEPS)}


def jd_utc(y, mo, d, h=0):
    return datetime(y, mo, d, h, tzinfo=timezone.utc).timestamp() / 86400 + 2440587.5


# ------------------------------------------------------------------ cart_to_kep

@pytest.mark.parametrize("el", [
    dict(e=0.30, q=0.80, tp=2461100.25, node=77.0, peri=250.0, i=5.5),
    dict(e=0.05, q=0.97, tp=2461100.5, node=10.0, peri=5.0, i=0.3),
    dict(e=0.19, q=0.95, tp=2461300.0, node=359.9, peri=0.1, i=11.9),
    dict(e=0.60, q=0.60, tp=2461290.0, node=200.0, peri=181.0, i=40.0),
    dict(e=0.10, q=1.05, tp=2461200.5, node=123.456, peri=300.0, i=2.0),   # tp = epoch
])
def test_cart_to_kep_roundtrip(el):
    ep = 2461200.5
    r, v = E.elements_to_state(el, ep)
    b = E.cart_to_kep(E.eq_to_ecl(r), E.eq_to_ecl(v), ep)
    assert b["e"] == pytest.approx(el["e"], abs=1e-10)
    assert b["q"] == pytest.approx(el["q"], abs=1e-10)
    assert b["tp"] - ep == pytest.approx(el["tp"] - ep, abs=1e-10)
    for k in ("node", "peri", "i"):
        d = (b[k] - el[k] + 180.0) % 360.0 - 180.0
        assert abs(d) < 1e-10, (k, b[k], el[k])
    # and back to a state: identical to 1e-12 au, au/day
    r2, v2 = E.elements_to_state(b, ep)
    assert np.abs(r2 - r).max() < 1e-12 and np.abs(v2 - v).max() < 1e-12


def test_cart_to_kep_wraps_tp_to_nearest_perihelion_and_rejects_unbound():
    ep = 2461200.5
    el = dict(e=0.2, q=0.9, tp=ep - 1000.0, node=30.0, peri=40.0, i=3.0)   # 2.7 periods away
    r, v = E.elements_to_state(el, ep)
    b = E.cart_to_kep(E.eq_to_ecl(r), E.eq_to_ecl(v), ep)
    P = 2 * math.pi / math.sqrt(I.GM / b["a"] ** 3)
    assert abs(b["tp"] - ep) <= P / 2 + 1e-9
    assert (b["tp"] - el["tp"]) / P == pytest.approx(round((b["tp"] - el["tp"]) / P), abs=1e-9)
    with pytest.raises(ValueError):
        E.cart_to_kep([1.0, 0, 0], [0, 0.03, 0], ep)       # faster than escape speed at 1 au (0.0244 au/d)


def test_eq_to_ecl_inverts_ecl_to_eq():
    x = np.array([0.3, -0.5, 0.7])
    assert np.abs(E.eq_to_ecl(I.ecl_to_eq(x)) - x).max() < 1e-15


# ------------------------------------------------------------------ synthetic start state

@pytest.mark.parametrize("mode", ["excess", "relative"])
def test_truth_start_is_0p0005_au_from_earth_with_drawn_vinf(mode):
    for k in range(20):
        dep = jd_utc(1960, 1, 1) + 1234.5 * k
        rng = np.random.default_rng([7, k])
        ts = E.truth_start(dep, rng, mode)
        r, v = ts["state"]
        er, ev = I.body_state("Earth", dep); sr, sv = I.body_state("Sun", dep)
        dr = (r + sr) - er; dv = (v + sv) - ev
        assert np.linalg.norm(dr) == pytest.approx(E.OFFSET_AU, abs=1e-13)                 # au
        vrel_kms = np.linalg.norm(dv) * I.AU_KM / 86400.0
        assert 1.0 <= ts["vinf_kms"] <= 4.0
        if mode == "relative":
            assert vrel_kms == pytest.approx(ts["vinf_kms"], abs=1e-9)
        else:   # excess speed: v^2 - 2 mu / r = v_inf^2
            assert vrel_kms ** 2 - 2 * E.MU_EARTH / (E.OFFSET_AU * I.AU_KM) == pytest.approx(ts["vinf_kms"] ** 2, abs=1e-8)
            assert vrel_kms > math.sqrt(2 * E.MU_EARTH / (E.OFFSET_AU * I.AU_KM))        # always escaping
        assert np.dot(dr, dv) / (np.linalg.norm(dr) * np.linalg.norm(dv)) == pytest.approx(1.0, abs=1e-12)  # same direction
        assert np.linalg.norm(ts["u"]) == pytest.approx(1.0, abs=1e-14)


def test_truth_start_direction_is_isotropic_and_vinf_uniform():
    rng = np.random.default_rng(3)
    dep = jd_utc(2000, 1, 1)
    out = [E.truth_start(dep, rng) for _ in range(3000)]
    u = np.array([o["u"] for o in out]); vi = np.array([o["vinf_kms"] for o in out])
    assert np.abs(u.mean(axis=0)).max() < 0.05
    assert np.abs(np.cov(u.T) - np.eye(3) / 3).max() < 0.03
    assert vi.mean() == pytest.approx(2.5, abs=0.06) and vi.min() >= 1.0 and vi.max() <= 4.0


# ------------------------------------------------------------------ departures draw

def test_draw_departures_per_era_dates_and_seed(tz):
    tz("Asia/Ho_Chi_Minh")
    a = E.draw_departures(DEPS, 60, 20261205)
    tz("UTC")
    b = E.draw_departures(load_departures(), 60, 20261205)
    assert [d["jcat"] for d in a] == [d["jcat"] for d in b]                  # independent of the time zone
    assert len(a) == 60
    for name, lo, hi in E.ERAS:
        sel = [d for d in a if d["era"] == name]
        assert len(sel) == 15 and all(lo <= d["jd"] < hi for d in sel)
    assert min(d["jd"] for d in a) >= jd_utc(1960, 1, 1) and max(d["jd"] for d in a) < jd_utc(2024, 1, 1)
    assert len({d["gidx"] for d in a}) == 60
    c = E.draw_departures(DEPS, 60, 1)
    assert [d["jcat"] for d in c] != [d["jcat"] for d in a]
    assert E.ERAS[0][1] == pytest.approx(jd_utc(1960, 1, 1), abs=1e-9)
    assert len(E.draw_departures(DEPS, 6, 20261205)) == 6                      # remainder goes to the earliest eras


# ------------------------------------------------------------------ cells

@pytest.mark.parametrize("n,rec,col", [
    (8, 8, "green"), (10, 8, "green"), (10, 7, "amber"), (7, 7, "amber"), (8, 7, "green"), (8, 6, "amber"), (100, 80, "green"),
    (100, 79, "amber"), (10, 2, "red"), (10, 3, "amber"), (5, 1, "red"), (3, 0, "red"), (1, 0, "red"),
    (10, 0, "red"), (15, 3, "red"), (15, 4, "amber"), (0, 0, "empty"), (2, 2, "amber")])
def test_colour_rules_exactly_as_A2(n, rec, col):
    assert E.colour(n, rec) == col


def test_bins_and_cells():
    assert [E.bin_of(y) for y in (1.0, 4.999, 5.0, 14.999, 15.0, 29.999, 30.0, 66.9, 67.0)] == [0, 0, 1, 1, 2, 2, 3, 3, 3]
    assert E.bin_of(67.1) is None
    rows = []
    for k in range(8):                                  # 8 objects at 10 yr, all recovered, class days / gravity
        rows.append(dict(mode="gravity_only", **{"class": "days"}, years_back=10.0, recovered=True))
    for k in range(10):                                 # 10 objects at 40 yr, 2 recovered
        rows.append(dict(mode="with_srp", **{"class": "year"}, years_back=40.0, recovered=k < 2))
    c = E.make_cells(rows)
    base = lambda x: {k: x[k] for k in ("n", "recovered", "rate", "colour")}
    assert base(c["gravity_only"]["days"]["5-15"]) == {"n": 8, "recovered": 8, "rate": 1.0, "colour": "green"}
    assert c["gravity_only"]["days"]["5-15"]["label"] == "model-mismatch mode"
    assert base(c["with_srp"]["year"]["30-67"]) == {"n": 10, "recovered": 2, "rate": 0.2, "colour": "red"}
    assert c["with_srp"]["days"]["0-5"]["colour"] == "empty" and c["with_srp"]["days"]["0-5"]["rate"] is None
    assert set(c) == set(E.MODES) and set(c["with_srp"]) == set(E.CLASSES)


# ------------------------------------------------------------------ error draws

def test_draw_elements_matches_covariance_and_rejects_invalid():
    C = np.diag([1e-4, 1e-4, 4.0, 1e-2, 1e-2, 1e-3]) ** 1.0
    C[0, 1] = C[1, 0] = 0.5e-4
    center = dict(e=0.1, q=0.9, tp=2461000.0, node=10.0, peri=20.0, i=3.0)
    rng = np.random.default_rng(1)
    els, rej = E.draw_elements(center, C, 20000, rng)
    X = np.array([[el[k] for k in E.LABELS] for el in els]) - np.array([center[k] for k in E.LABELS])
    assert rej == 0
    assert np.abs(np.cov(X.T) - C).max() < 0.05 * np.abs(C).max()
    # near e = 0 half the draws would be negative: they must be rejected and re-drawn
    c0 = dict(center, e=0.0005)
    els, rej = E.draw_elements(c0, C, 500, np.random.default_rng(2))
    assert len(els) == 500 and rej > 0 and all(0 <= el["e"] < 1 and el["q"] > 0 for el in els)


# ------------------------------------------------------------------ forward truth + round trip

def _pipeline_truth(jcat, seed=20261205, mode="excess"):
    g, d = BY_JCAT[jcat]
    rng = np.random.default_rng([seed, 1, g])
    ts = E.truth_start(d["jd"], rng, mode)
    disc = E.find_discovery(d["jd"], ts["state"])
    return d, ts, disc


@pytest.mark.slow
def test_discovery_is_last_pass_and_state_matches_distance():
    d, ts, disc = _pipeline_truth("D00127")
    assert disc is not None
    ep, dpass = disc
    assert ep - d["jd"] >= 365.0 and ep <= E.END_JD and dpass < 0.05
    assert (ep - d["jd"]) / E.FINE == pytest.approx(round((ep - d["jd"]) / E.FINE), abs=1e-6)   # on the dep-anchored grid
    r, v = E.forward_state(d["jd"], ts["state"], E.BETA, ep)
    er, _ = I.body_state("Earth", ep); sr, _ = I.body_state("Sun", ep)
    assert np.linalg.norm(r + sr - er) == pytest.approx(dpass, abs=1e-7)       # geocentric distance preserved
    assert I.rebound.__name__ == "rebound"                                       # shim removed again
    # 'last pass' rule: no later local minimum of the 2-day samples under 0.04 au (a refined minimum is never larger)
    grid = list(np.arange(ep + 5.0, E.END_JD, 2.0))
    if len(grid) > 2:
        T, D, _ = I._integrate(d["jd"], [ts["state"]], grid, [E.BETA])
        k = np.arange(1, len(T) - 1)
        later = k[(D[k, 0] <= D[k - 1, 0]) & (D[k, 0] <= D[k + 1, 0]) & (D[k, 0] < 0.04)]
        assert len(later) == 0


@pytest.mark.slow
def test_forward_then_backward_roundtrip_recovers_departure():
    """No orbit error, no clones: the exact truth elements, integrated back with the true sunlight pressure,
    must be within 75,000 km of Earth on launch day (the start offset is 14,960 km) for at least 2 of 4 samples."""
    ok = []
    for jcat in ("D00919", "D00127", "D00825", "D00820"):
        d, ts, disc = _pipeline_truth(jcat)
        assert disc is not None, jcat
        ep, _ = disc
        r, v = E.forward_state(d["jd"], ts["state"], E.BETA, ep)
        el = E.cart_to_kep(E.eq_to_ecl(r), E.eq_to_ecl(v), ep)
        st = E.elements_to_state(el, ep)
        T, D = E.back_integrate(ep, [st], d["jd"], True)
        dm = E.window_min_km(T, D, d["jd"])[0]
        ok.append((jcat, dm))
    n_ok = sum(dm < E.THRESH_KM for _, dm in ok)
    assert n_ok >= 2, ok
    assert all(dm < 5e5 for _, dm in ok), ok          # nothing wildly off (21 yr and under)


@pytest.mark.slow
def test_gravity_only_back_integration_misses_a_srp_truth_after_decades():
    """Sanity of the two modes: for a 21-yr-old truth the sunlight-pressure back-integration lands near Earth on
    launch day while the gravity-only one does not (A2's reason for running both)."""
    d, ts, disc = _pipeline_truth("D00820")
    ep, _ = disc
    r, v = E.forward_state(d["jd"], ts["state"], E.BETA, ep)
    st = E.elements_to_state(E.cart_to_kep(E.eq_to_ecl(r), E.eq_to_ecl(v), ep), ep)
    dm = {}
    for srp in (True, False):
        T, D = E.back_integrate(ep, [st], d["jd"], srp)
        dm[srp] = E.window_min_km(T, D, d["jd"])[0]
    assert dm[True] < E.THRESH_KM < dm[False]


# ------------------------------------------------------------------ borrowed covariances

@pytest.mark.network
def test_pick_borrowed_is_seeded_filtered_and_complete():
    import json
    neo = json.loads(E.NEO_LIST.read_text()); F = neo["fields"]
    rows = {str(r[F.index("pdes")]): dict(zip(F, r)) for r in neo["data"]}
    a = E.pick_borrowed(20261205)
    b = E.pick_borrowed(20261205)
    for cls, (lo, hi) in E.CLASSES.items():
        got = a[cls]["borrowed"]
        assert len(got) == 5 and [g["des"] for g in got] == [g["des"] for g in b[cls]["borrowed"]]
        for g in got:
            r = rows[g["des"]]
            assert 0.85 <= float(r["a"]) <= 1.15 and float(r["e"]) < 0.2 and float(r["i"]) < 12
            assert lo <= g["data_arc"] <= hi and lo <= float(r["data_arc"]) <= hi
            C = np.array(g["C"]); assert C.shape == (6, 6) and np.allclose(C, C.T, rtol=1e-6, atol=1e-18)
    assert len({g["des"] for c in a.values() for g in c["borrowed"]}) == 20


# ------------------------------------------------------------------ A3 control gate

def _rows(mode, n, n_ok):
    return [dict(mode=mode, jcat=f"J{k}", dep_jd=2450000.5 + k, years_back=10.0, control_min_dist_km=(1e4 if k < n_ok else 1e6))
            for k in range(n)]


def test_control_gate_needs_95_percent_in_each_gated_mode():
    rows = _rows("gravity_only", 20, 19) + _rows("with_srp", 20, 19)
    g, valid = E.gate_verdict(rows, ["gravity_only", "with_srp"])
    assert valid and g["with_srp"]["passed"] and g["gravity_only"]["fraction"] == 0.95
    g, valid = E.gate_verdict(_rows("gravity_only", 20, 19) + _rows("with_srp", 20, 18), ["gravity_only", "with_srp"])
    assert not valid and not g["with_srp"]["passed"] and g["gravity_only"]["passed"]
    # a mode that is not gated cannot fail the run, but at least one mode must be gated
    g, valid = E.gate_verdict(_rows("gravity_only", 20, 0) + _rows("with_srp", 20, 20), gate_modes=["with_srp"])
    assert valid and not g["gravity_only"]["passed"] and not g["gravity_only"]["gated"]
    assert not E.gate_verdict(_rows("with_srp", 20, 20), gate_modes=[])[1]


def test_failed_gate_leaves_cells_uncoloured():
    rows = [dict(mode=m, **{"class": "days"}, years_back=10.0, recovered=True) for m in E.MODES for _ in range(8)]
    c = E.make_cells(rows, {"gravity_only": False, "with_srp": True})
    assert c["gravity_only"]["days"]["5-15"]["colour"] == "uncoloured" and c["gravity_only"]["days"]["5-15"]["n"] == 8
    assert c["with_srp"]["days"]["5-15"]["colour"] == "green"


# ------------------------------------------------------------------ checkpoints / resume

def test_objects_csv_is_checkpointed_and_resume_skips_finished_objects(tmp_path, monkeypatch):
    deps = [dict(jd=2440000.5 + 50 * k, jcat=f"J{k:03d}", name=f"o{k}", era="1960-79", gidx=k) for k in range(4)]
    cov = {"des": "X", "name": "X", "data_arc": 5, "cov_epoch": 0.0, "sigma": {}, "C": np.eye(6).tolist()}
    monkeypatch.setattr(E, "load_departures", lambda: deps)
    monkeypatch.setattr(E, "draw_departures", lambda d, n, s: deps)
    monkeypatch.setattr(E, "pick_borrowed", lambda s: {c: {"n_candidates": 1, "borrowed": [cov]} for c in E.CLASSES})
    monkeypatch.setattr(E, "truth_start", lambda jd, rng, mode="excess": {"state": None})
    monkeypatch.setattr(E, "find_discovery", lambda jd, st: (jd + 3.0 * 365.25, 0.01))
    calls, crash_done = [], []

    def proc(a):
        d, disc = a[0], a[5]
        calls.append(d["jcat"])
        if d["jcat"] == "J002" and not crash_done:
            crash_done.append(1); raise RuntimeError("timeout")  # simulated crash on the third object
        rows = [{"jcat": d["jcat"], "dep_jd": d["jd"], "class": c, "mode": m, "years_back": 3.0, "recovered": True,
                 "frac_depart": 1.0, "control_min_dist_km": 1e4, "vinf_kms": 2.0}
                for c in E.CLASSES for m in E.MODES]
        return {"dep": d, "status": "ok", "rows": rows, "seconds": 0.0, "vinf_kms": 2.0, "ep": disc[0]}
    monkeypatch.setattr(E, "process_object", proc)
    with pytest.raises(RuntimeError):
        E.main(["--workers", "1", "--out", str(tmp_path)])
    assert (tmp_path / "objects.csv").read_text().count("J000") == len(E.CLASSES) * len(E.MODES) and "J002" not in (tmp_path / "objects.csv").read_text()
    calls.clear()
    E.main(["--workers", "1", "--out", str(tmp_path), "--resume"])
    assert calls == ["J002", "J003"]                              # J000, J001 not recomputed
    s = json.loads((tmp_path / "cells.json").read_text())
    assert s["n_surviving"] == 4 and s["run_valid"]
    assert s["provenance"]["versions"]["rebound"] and s["provenance"]["git_commit"] is not None
