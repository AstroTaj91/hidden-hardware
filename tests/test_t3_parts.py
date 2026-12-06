"""PROTOCOL A11: splitting an object's particles into parts and merging them reproduces run_object exactly."""
import json
import numpy as np
from hh import t3_check as T


def _fake_build(k, a8):
    keys = [("control", "-", -1)]
    for cls in T.KEY_CLASSES:
        for mode in T.KEY_MODES:
            keys += [(cls, mode, j) for j in range(T.N_CLONES + 1)]
    jobs = list(range(len(keys)))
    return "S1", 2440000.5, 2450000.5, jobs, keys


def _fake_job(i):
    return float("nan") if i % 37 == 5 else float((i * 7919) % 200000)


class _Pool:
    def __init__(self, n): pass
    def __enter__(self): return self
    def __exit__(self, *a): return False
    def map(self, f, xs, chunksize=1): return [f(x) for x in xs]


def test_parts_merge_equals_single_run(tmp_path, monkeypatch):
    monkeypatch.setattr(T, "build_jobs", _fake_build)
    monkeypatch.setattr(T, "_job", _fake_job)
    monkeypatch.setattr(T, "Pool", _Pool)
    whole = T.run_object(3, None, tmp_path / "whole", 1)
    for p in range(8):
        T.run_part(3, p, 8, None, tmp_path / "parts", 1)
    merged = T.merge_parts(3, [tmp_path / "parts"], None, tmp_path / "merged")
    assert merged["cells"] == whole["cells"]
    assert np.isnan(merged["control_km"]) == np.isnan(whole["control_km"]) or merged["control_km"] == whole["control_km"]
    assert merged["a11_parts"] == 8


def test_merge_refuses_missing_part(tmp_path, monkeypatch):
    monkeypatch.setattr(T, "build_jobs", _fake_build)
    monkeypatch.setattr(T, "_job", _fake_job)
    monkeypatch.setattr(T, "Pool", _Pool)
    for p in range(7):
        T.run_part(3, p, 8, None, tmp_path / "parts", 1)
    import pytest
    with pytest.raises(SystemExit):
        T.merge_parts(3, [tmp_path / "parts"], None, tmp_path / "merged")
