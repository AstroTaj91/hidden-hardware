"""PROTOCOL A6: wall-clock budget, per-particle fallback, timeouts count as not recovered and uncolour a cell."""
import numpy as np
import hh.integrate as I
import hh.envelope as E


def _fake(stuck):
    def f(ep, states, grid, betas=None, budget=None):
        if len(states) > 1 and any(id(s) in stuck for s in states):
            raise I.BudgetExceeded("group")
        if len(states) == 1 and id(states[0]) in stuck:
            raise I.BudgetExceeded("one")
        n = len(grid)
        return np.array(grid, float), np.full((n, len(states)), 1e-4), np.full((n, len(states)), 1e-3)
    return f


def test_group_overrun_falls_back_and_marks_only_stuck(monkeypatch):
    states = [object() for _ in range(5)]
    monkeypatch.setattr(I, "_integrate_assist", _fake({id(states[2])}))
    T, D, V = I._integrate_budgeted(0.0, states, [3.0, 2.0, 1.0])
    assert D.shape == (3, 5)
    assert np.isnan(D[:, 2]).all() and np.isfinite(np.delete(D, 2, axis=1)).all()


def test_no_overrun_is_single_group_call(monkeypatch):
    calls = []
    def f(ep, states, grid, betas=None, budget=None):
        calls.append(len(states)); n = len(grid)
        return np.array(grid, float), np.zeros((n, len(states))), np.zeros((n, len(states)))
    monkeypatch.setattr(I, "_integrate_assist", f)
    I._integrate_budgeted(0.0, [1, 2, 3], [2.0, 1.0])
    assert calls == [3]


def test_nan_distance_is_not_recovered():
    T = np.array([10.0, 10.5, 11.0])
    D = np.array([[1e-6, np.nan], [1e-6, np.nan], [1e-6, np.nan]])
    dm = E.window_min_km(T, D, 10.0)
    assert dm[0] < E.THRESH_KM and not (dm[1] < E.THRESH_KM)


def _row(rec, n_to, n_cl=100):
    return {"mode": "with_srp", "class": "year", "years_back": 3.0, "recovered": rec,
            "n_timeout": n_to, "n_clones": n_cl}


def test_cell_uncoloured_when_over_5_percent_timed_out():
    rows = [_row(True, 6) for _ in range(10)]               # 6 % timed out
    c = E.make_cells(rows)["with_srp"]["year"]["0-5"]
    assert c["colour"] == "uncoloured" and c["clones_timed_out"] == 60
    rows = [_row(True, 5) for _ in range(10)]               # exactly 5 %: still coloured
    assert E.make_cells(rows)["with_srp"]["year"]["0-5"]["colour"] == "green"


def test_full_run_cannot_be_saved_with_failing_tests():
    import yaml
    from pathlib import Path
    wf = yaml.safe_load(Path(__file__).resolve().parents[1].joinpath(".github/workflows/envelope.yml").read_text())
    jobs = wf["jobs"]
    assert jobs["tests"]["outputs"]["passed"] == "${{ steps.tests.outcome }}"
    assert "tests" in jobs["combine"]["needs"]
    gate = next(st for st in jobs["combine"]["steps"] if st.get("name", "").startswith("Fail unless"))
    assert 'needs.tests.outputs.passed }}" = "success"' in gate["run"]


def test_combine_reports_the_shards_backend():
    import inspect
    src = inspect.getsource(E.combine)
    assert '_shard_backend' in src and 'summary["backend"]' in src


# ------------------------------------------------------------------ A8
def test_a2_grid_matches_run_back_exactly(monkeypatch):
    seen = {}
    def spy(ep, states, grid, betas=None):
        seen["g"] = list(grid); n = len(grid)
        return np.array(grid), np.zeros((n, 1)), np.zeros((n, 1))
    monkeypatch.setattr(I, "_integrate", spy)
    ep, dep = 2451000.5, 2449000.25
    I.run_back(ep, [None], dep, sample_dt=E.FINE, windows=[(dep, dep + 1.0)])
    assert seen["g"] == E.a2_grid(ep, dep)


def test_envelope_grid_keeps_a2_times_and_adds_decoy_days():
    ep, dep = 2451000.5, 2449000.25
    dec = E.decoy_dates(dep, ep, 20261205, 3)
    g = E.envelope_grid(ep, dep, dec)
    assert set(E.a2_grid(ep, dep)) <= set(g) and g == sorted(g, reverse=True)
    assert len(dec) == E.N_DECOYS and all(dep + 30 <= d <= ep - 30 for d in dec)
    for d in dec:
        assert any(abs(t - d) < 1e-9 for t in g) and any(abs(t - (d + 1.0)) < 1e-6 for t in g)


def test_no_decoys_when_span_too_short():
    assert E.decoy_dates(2450000.0, 2450059.0, 1, 1) == []


def test_fitted_betas_rules():
    n = 2000
    layout, k = {}, 1
    for c in E.CLASSES:
        layout[c] = k; k += 1 + n
    b = np.array(E.fitted_betas(layout, n, k, 20261205, 7))
    assert b[0] == E.BETA                                            # control keeps the true A/m
    days = b[layout["days"]: layout["days"] + 1 + n]
    assert days.min() >= 0 and days.max() <= 2 * E.BETA and abs(days.mean() / E.BETA - 1) < 0.1
    for c, sig in E.AM_REL.items():
        v = b[layout[c] + 1: layout[c] + 1 + n] / b[layout[c]]
        assert abs(v.std() - sig) < 0.15 * sig and (b[layout[c]: layout[c] + 1 + n] >= 0).all()
    assert E.fitted_betas(layout, n, k, 20261205, 7) == b.tolist()    # reproducible


def test_false_alarm_rate_in_cells():
    rows = [{"mode": "with_srp", "class": "year", "years_back": 20.0, "recovered": True, "n_clones": 100,
             "n_timeout": 0, "decoy_hits": h, "n_decoys": 10} for h in (0, 1, 0, 0, 0, 0, 0, 0, 0, 1)]
    c = E.make_cells(rows)["with_srp"]["year"]["15-30"]
    assert c["decoys"] == 100 and c["decoy_hits"] == 2 and abs(c["false_alarm_rate"] - 0.02) < 1e-12
