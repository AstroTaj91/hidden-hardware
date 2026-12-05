"""Sharding and --combine (hh/envelope.py). All expensive steps are faked; N-body default, offline."""
import json
from pathlib import Path

import numpy as np
import pytest

from hh import envelope as E

N = 14


@pytest.fixture
def fakes(monkeypatch):
    deps = [dict(jd=2440000.5 + 400 * k, jcat=f"J{k:03d}", name=f"o{k}", era="1960-79", gidx=100 + k) for k in range(N)]
    cov = {"des": "X", "name": "X", "data_arc": 5, "cov_epoch": 0.0, "sigma": {}, "C": np.eye(6).tolist()}
    seen = {"disc": [], "proc": []}

    def disc(jd, st):
        k = round((jd - 2440000.5) / 400)
        seen["disc"].append(k)
        return None if k % 5 == 4 else (jd + (2.0 + 3.0 * (k % 7)) * 365.25, 0.01 * (1 + k % 3))

    def proc(a):
        d, covs, n, seed, i, p, sm = a
        k = int(d["jcat"][1:])
        seen["proc"].append((k, i))
        if k == 6:
            return {"dep": d, "status": "unbound", "rows": [], "seconds": 1.0, "vinf_kms": 2.0}
        yrs = (p[0] - d["jd"]) / 365.25
        rows = [{"jcat": d["jcat"], "dep_jd": d["jd"], "class": c, "mode": m, "years_back": yrs,
                 "recovered": (k + len(c)) % 3 != 0, "frac_depart": 0.5,
                 "control_min_dist_km": 1e4 if (m == "with_srp" or k % 2) else 1e6, "vinf_kms": 2.0}
                for c in E.CLASSES for m in E.MODES]
        return {"dep": d, "status": "ok", "rows": rows, "seconds": 2.0, "vinf_kms": 2.0, "ep": p[0]}
    monkeypatch.setattr(E, "load_departures", lambda: deps)
    monkeypatch.setattr(E, "draw_departures", lambda d, n, s: [dict(x) for x in deps])
    monkeypatch.setattr(E, "pick_borrowed", lambda s: {c: {"n_candidates": 1, "borrowed": [cov]} for c in E.CLASSES})
    monkeypatch.setattr(E, "truth_start", lambda jd, rng, mode="excess": {"state": None})
    monkeypatch.setattr(E, "find_discovery", disc)
    monkeypatch.setattr(E, "process_object", proc)
    return seen


def _single(tmp_path):
    return E.main(["--workers", "1", "--n-objects", str(N), "--out", str(tmp_path / "single")])


def _shards(tmp_path, n, which=None):
    for i in (range(n) if which is None else which):
        E.main(["--workers", "1", "--n-objects", str(N), "--out", str(tmp_path / "multi"), "--shard", str(i),
                "--n-shards", str(n)])
    return [str(tmp_path / "multi" / f"shard_{i}") for i in (range(n) if which is None else which)]


def _comb(tmp_path, dirs, *extra):
    return E.main(["--combine", *dirs, "--n-objects", str(N), "--out", str(tmp_path / "comb"), *extra])


def test_shard_keeps_draw_index_mod_n_before_forward_pass_and_uses_draw_index_for_rotation(tmp_path, fakes):
    _shards(tmp_path, 3, which=[1])
    assert sorted(fakes["disc"]) == [k for k in range(N) if k % 3 == 1]        # only own departures forward-passed
    assert all(i == k for k, i in fakes["proc"]) and {k for k, _ in fakes["proc"]} <= {1, 7, 13, 4, 10}
    assert (tmp_path / "multi/shard_1/shard.json").exists() and (tmp_path / "multi/shard_1/objects.csv").exists()


@pytest.mark.parametrize("n_shards", [2, 3, 5])
def test_combined_cells_identical_to_single_run(tmp_path, fakes, n_shards):
    single = _single(tmp_path)
    dirs = _shards(tmp_path, n_shards)
    comb = _comb(tmp_path, dirs)
    for k in ("cells", "control_gate", "run_valid", "run_status", "excluded", "n_surviving", "n_drawn",
              "borrowed_objects", "n_candidates_per_class", "params"):
        assert json.dumps(single[k], sort_keys=True) == json.dumps(comb[k], sort_keys=True), k
    assert single["excluded"]["no_earth_pass"] == 2 and single["excluded"]["unbound_or_invalid_orbit_at_discovery"] == 1
    assert [s["shard"] for s in comb["provenance"]["shards"]] == list(range(n_shards))
    assert comb["provenance"]["provenance_consistent"]
    # cells.json on disk equals the returned summary
    assert json.loads((tmp_path / "comb/cells.json").read_text())["cells"] == comb["cells"]


def test_cells_equal_make_cells_on_the_same_rows(tmp_path, fakes):
    dirs = _shards(tmp_path, 4)
    comb = _comb(tmp_path, dirs)
    rows = E._load_rows(tmp_path / "comb/objects.csv")
    assert json.dumps(E.make_cells(rows, {m: comb["run_valid"] for m in E.MODES}), sort_keys=True) == \
        json.dumps(comb["cells"], sort_keys=True)


def test_combine_fails_loudly_on_missing_or_duplicated_departures(tmp_path, fakes):
    dirs = _shards(tmp_path, 3, which=[0, 1])                      # shard 2 never ran
    with pytest.raises(SystemExit, match="missing"):
        _comb(tmp_path, dirs)
    full = _shards(tmp_path, 3)
    with pytest.raises(SystemExit, match="more than one"):
        _comb(tmp_path, full + [full[0]])
    s = _comb(tmp_path, dirs, "--allow-incomplete")                 # marks the run invalid, colours nothing
    assert not s["run_valid"] and "incomplete" in s["run_status"] and len(s["missing_departures"]) == 4
    cols = {v["colour"] for m in s["cells"].values() for c in m.values() for v in c.values()}
    assert cols <= {"uncoloured"}


def test_combine_rejects_shards_with_different_borrowed_or_params(tmp_path, fakes):
    dirs = _shards(tmp_path, 2)
    p = Path(dirs[1]) / "shard.json"
    m = json.loads(p.read_text()); m["params"]["clones"] = 7; p.write_text(json.dumps(m))
    with pytest.raises(SystemExit, match="disagree"):
        _comb(tmp_path, dirs)


def test_combine_marks_run_invalid_when_shards_ran_different_commits(tmp_path, fakes):
    dirs = _shards(tmp_path, 2)
    p = Path(dirs[1]) / "shard.json"
    m = json.loads(p.read_text()); m["provenance"]["git_commit"] = "deadbeef"; p.write_text(json.dumps(m))
    s = _comb(tmp_path, dirs)
    assert not s["run_valid"] and not s["provenance"]["provenance_consistent"]


def test_shard_resume_reuses_forward_passes_and_finished_objects(tmp_path, fakes):
    _shards(tmp_path, 2, which=[0])
    fakes["disc"].clear(); fakes["proc"].clear()
    E.main(["--workers", "1", "--n-objects", str(N), "--out", str(tmp_path / "multi"), "--shard", "0",
            "--n-shards", "2", "--resume"])
    assert fakes["disc"] == [] and fakes["proc"] == []
