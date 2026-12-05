"""Independent audit 2 (Mission 11 envelope test, ASSIST backend, workflows). Offline.

Every test here is written to FAIL on main @ 0070332 and states the defect it proves. Nothing under audit is
edited. Spec references are to PROTOCOL.md A2-A4. JDs are compared with abs= tolerances only.
"""
import json, re, subprocess, sys, textwrap
from pathlib import Path
from types import ModuleType

import numpy as np
import pytest

from conftest import ROOT
from hh import envelope as E
from hh import integrate as I

WF = ROOT / ".github/workflows"


# ------------------------------------------------------------------ 1. back-integration through Earth's centre

def test_exact_control_back_integration_finishes():
    """DEFECT (runtime, can kill the full run). truth_start puts position AND velocity along the same unit
    vector u, so the start is a purely radial escape (zero angular momentum about Earth). back_integrate then
    integrates to dep - 2 d, i.e. 2 days PAST the start, so a good control (or clone) falls back radially through
    Earth's centre ~0.02 d before departure. IAS15's step collapses there and the run never returns.
    Proof: a 3-day forward/backward round trip of the exact truth (N-body backend, seconds normally) does not
    finish in 90 s. Stopping at dep (the A2 window is [dep, dep+1 d]) returns in 0.02 s with 14,960 km."""
    code = textwrap.dedent(f"""
        import sys, numpy as np
        sys.path.insert(0, {str(ROOT)!r})
        from hh import envelope as E
        dep = 2455000.5
        ts = E.truth_start(dep, np.random.default_rng([1, 2, 3]))
        ep = dep + 3.0
        st = E.forward_state(dep, ts["state"], E.BETA, ep)
        T, D = E.back_integrate(ep, [st], dep, True)
        print(E.window_min_km(T, D, dep)[0])
    """)
    try:
        out = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True, timeout=90)
    except subprocess.TimeoutExpired:
        pytest.fail("back_integrate of an exact 3-day control did not finish in 90 s (radial fall through "
                    "Earth's centre before departure)")
    assert out.returncode == 0, out.stderr
    assert float(out.stdout.split()[-1]) < E.THRESH_KM


def test_back_integrate_does_not_run_past_departure(monkeypatch):
    """Cause of the hang above: the requested end time is dep - 2 d although only [dep, dep + 1 d] is used."""
    dep = 2455000.5
    ts = E.truth_start(dep, np.random.default_rng([1, 2, 3]))
    (er, ev), (sr, sv) = I.earth_sun_state(dep)
    dr, dv = ts["state"][0] + sr - er, ts["state"][1] + sv - ev
    assert np.linalg.norm(np.cross(dr, dv)) / (np.linalg.norm(dr) * np.linalg.norm(dv)) < 1e-12   # radial start
    seen = {}

    def spy(ep, states, t_end_jd, **k):
        seen["t_end"] = t_end_jd
        return np.array([dep]), np.zeros((1, len(states))), np.zeros((1, len(states)))
    monkeypatch.setattr(I, "run_back", spy)
    E.back_integrate(dep + 400.0, [ts["state"]], dep, True)
    assert seen["t_end"] >= dep - E.TOL, f"integrates {dep - seen['t_end']:.2f} d past departure through Earth"


# ------------------------------------------------------------------ 2-5. main(): control gate and cells (A3, A4)

def _run_main(tmp_path, monkeypatch, ctl_km, argv=()):
    """Run envelope.main with every expensive step faked. ctl_km = {mode: control distance (km)}; 8 objects at
    2-3 yr and 8 at 20 yr, all clones recovered."""
    deps = [dict(jd=2440000.5 + 50 * k, jcat=f"J{k:03d}", name=f"obj{k}", era="1960-79", gidx=k) for k in range(16)]
    cov = {"des": "X", "name": "X", "data_arc": 5, "cov_epoch": 0.0, "sigma": {}, "C": np.eye(6).tolist()}
    monkeypatch.setattr(E, "load_departures", lambda: deps)
    monkeypatch.setattr(E, "draw_departures", lambda d, n, s: deps)
    monkeypatch.setattr(E, "pick_borrowed", lambda s: {c: {"n_candidates": 1, "borrowed": [cov]} for c in E.CLASSES})
    monkeypatch.setattr(E, "truth_start", lambda jd, rng, mode="excess": {"state": None})
    monkeypatch.setattr(E, "find_discovery", lambda jd, st: (jd + (2.5 if int((jd - 2440000.5) / 50) < 8 else 20.0)
                                                               * 365.25, 0.01))

    def fake_process(a):
        d, covs, n, seed, i, disc, sm = a
        rows = [{"jcat": d["jcat"], "dep_jd": d["jd"], "class": c, "mode": m,
                 "years_back": (disc[0] - d["jd"]) / 365.25, "recovered": True, "frac_depart": 1.0,
                 "control_min_dist_km": ctl_km.get(m, ctl_km["with_srp"])} for c in E.CLASSES for m in E.MODES]  # srp_fitted control = true A/m, as with_srp
        return {"dep": d, "status": "ok", "rows": rows, "seconds": 0.0, "vinf_kms": 2.0, "ep": disc[0]}
    monkeypatch.setattr(E, "process_object", fake_process)
    E.main(["--workers", "1", "--out", str(tmp_path), *argv])
    return json.loads((tmp_path / "cells.json").read_text())


def _colours(cells, mode):
    return {v["colour"] for c in cells[mode].values() for v in c.values()}


def test_A3_failed_gate_colours_no_cell(tmp_path, monkeypatch):
    """DEFECT vs A3 item 4: 'Otherwise the run is reported as failed, and no cells are coloured.'
    When the with_srp gate fails, make_cells still colours the (ungated) gravity_only cells."""
    s = _run_main(tmp_path, monkeypatch, {"with_srp": 1e6, "gravity_only": 1e4}, ["--gate-modes", "with_srp"])
    assert not s["run_valid"]
    assert _colours(s["cells"], "gravity_only") <= {"uncoloured"}, _colours(s["cells"], "gravity_only")


def test_A4_default_gate_is_with_srp_only(tmp_path, monkeypatch):
    """DEFECT vs A4 item 1: the 95 % gate applies to with_srp only. The CLI default --gate-modes is
    'gravity_only,with_srp', so `python -m hh.envelope` with defaults reports a physically expected
    gravity-only control loss as a FAILED run (only the workflow input happens to pass with_srp)."""
    s = _run_main(tmp_path, monkeypatch, {"with_srp": 1e4, "gravity_only": 1e6})
    assert s["run_valid"], s["control_gate"]


def test_A4_gravity_only_cells_marked_model_mismatch(tmp_path, monkeypatch):
    """DEFECT vs A4 item 2: gravity-only cells must be 'marked "model-mismatch mode"'. Nothing marks them."""
    s = _run_main(tmp_path, monkeypatch, {"with_srp": 1e4, "gravity_only": 1e4}, ["--gate-modes", "with_srp"])
    assert "model-mismatch" in json.dumps(s["cells"]["gravity_only"]) + json.dumps(s["control_gate"]["gravity_only"])


def test_A4_gravity_only_control_recovery_reported_by_age(tmp_path, monkeypatch):
    """DEFECT vs A4 item 2: 'No sweep claim may rest on a gravity-only cell older than the age where its control
    recovery drops below 95 %.' That age needs control recovery per years-back bin; only one pooled fraction is
    written, so the age limit cannot be read from cells.json (objects.csv has the raw distances only)."""
    s = _run_main(tmp_path, monkeypatch, {"with_srp": 1e4, "gravity_only": 1e4}, ["--gate-modes", "with_srp"])
    g = s["control_gate"]["gravity_only"]
    assert any(b in json.dumps(g) for b in ("0-5", "5-15", "15-30", "30-67")), g


# ------------------------------------------------------------------ 6-8. workflows

@pytest.mark.parametrize("wf", ["envelope.yml", "rerun-t2.yml"])
def test_workflow_de421_url_exists(wf):
    """DEFECT (blocks every Actions run): naif .../spk/planets/de421.bsp returns 404 (Actions run 47525280978,
    step 'Download ephemerides', curl exit 22). DE421 lives under spk/planets/a_old_versions/."""
    txt = (WF / wf).read_text()
    assert "generic_kernels/spk/planets/de421.bsp" not in txt


def test_workflow_does_not_push_failed_or_selftest_runs_over_results():
    """DEFECT (reproducibility): the commit step runs `if: always()`, rebuilds the branch from main with
    `git checkout -B envelope-results` and force-pushes. A failed run (run 47525280978 did exactly this) or a
    later self-test replaces the full run's results on the branch; artifacts expire."""
    txt = (WF / "envelope.yml").read_text()
    step = txt[txt.index("name: Commit results to branch envelope-results"):]
    cond = re.search(r"if:\s*(.+)", step).group(1)
    assert "always()" not in cond, "results branch is force-pushed even when the run failed"
    assert "checkout -B envelope-results" not in step or "selftest" in step, \
        "self-test and full run share one force-pushed branch"


def test_envelope_step_fails_when_python_fails():
    """DEFECT (a crashed run is reported as success and its partial output committed): the 'Envelope run'
    step pipes `python -m hh.envelope ... | tee envelope.log` but has no `shell: bash`, so Actions runs it with
    `bash -e {0}` (no pipefail; seen in run 47525280978's logs) and the step's status is tee's. The pytest step
    sets `shell: bash` (-eo pipefail) and is fine."""
    txt = (WF / "envelope.yml").read_text()
    step = txt[txt.index("- name: Envelope run (ASSIST)"):txt.index("- name: Save logs")]
    assert "| tee" in step
    assert re.search(r"shell:\s*bash\b", step) or "pipefail" in step, step


def test_rerun_t2_cannot_relabel_old_nbody_results_as_assist():
    """DEFECT (wrong provenance): rerun-t2.yml pipes each script into tee under `bash -e` (no pipefail). If
    hh.t2_departure or hh.approaches crashes on ASSIST, the step still succeeds and 'Collect outputs' copies the
    COMMITTED N-body files results/t2_departure.json and results/method_proof_approaches.json to
    *_assist.json, which are then pushed as the ASSIST re-runs of A3 item 5."""
    txt = (WF / "rerun-t2.yml").read_text()
    piped = [l for l in txt.splitlines() if "| tee" in l]
    assert piped
    assert re.search(r"^\s*(defaults:|shell:\s*bash)", txt, re.M) or "pipefail" in txt, piped


def test_workflows_pin_integrator_versions():
    """DEFECT (reproducibility): `pip install rebound assist reboundx` is unpinned. Actions resolved
    rebound 4.6.0 / reboundx 4.6.2 / assist 1.2.3 (assist requires rebound<5); this workspace has rebound 5.2.3,
    where libassist does not load. The numbers depend on whatever PyPI serves on the day."""
    for wf in ("envelope.yml", "rerun-t2.yml"):
        line = next(l for l in (WF / wf).read_text().splitlines() if "pip install" in l)
        for pkg in ("rebound", "assist", "reboundx"):
            assert re.search(rf"\b{pkg}==", line), (wf, pkg, line)


def test_cells_json_records_software_and_ephemeris(tmp_path, monkeypatch):
    """DEFECT (traceability): cells.json records backend='assist' but not the rebound/assist versions, the
    ephemeris files (name or checksum) or the git commit, so a number cannot be traced to code + data."""
    s = _run_main(tmp_path, monkeypatch, {"with_srp": 1e4, "gravity_only": 1e4}, ["--gate-modes", "with_srp"])
    blob = json.dumps(s)
    assert "rebound" in blob and ("git" in blob or "commit" in blob), sorted(s)


# ------------------------------------------------------------------ 9. ASSIST errors are silent

def test_assist_error_status_is_not_ignored(monkeypatch):
    """DEFECT (silent wrong numbers): ASSIST's assist_integrate_or_interpolate (src/assist.c) only PRINTS
    'Error: simulation exited with status ...' / 'cannot interpolate ...' and leaves the previous state in
    sim.particles. _integrate_assist never checks sim status, so stale positions become distances."""
    class Eph:
        jd_ref = 2451545.0
        def __init__(self, *a): pass
        def get_particle(self, name, t):
            from types import SimpleNamespace as S
            (r, v) = I.body_state(name, t + 2451545.0)
            return S(x=r[0], y=r[1], z=r[2], vx=v[0], vy=v[1], vz=v[2])

    class Ex:
        def __init__(self, sim, eph):
            self.sim = sim; self.n = 0; self.forces = []
        def integrate_or_interpolate(self, t):
            self.n += 1
            if self.n >= 2:                      # what libassist does on an error: status > 0, state unchanged
                self.sim._status = 1
                return
            self.sim.t = t

    mod = ModuleType("assist"); mod.Ephem = Eph; mod.Extras = Ex
    monkeypatch.setitem(sys.modules, "assist", mod)
    monkeypatch.setenv("HH_BACKEND", "assist")
    monkeypatch.setenv("HH_EPH_PLANETS", "x"); monkeypatch.setenv("HH_EPH_ASTEROIDS", "y")
    I.reset_ephem()
    try:
        ep = 2458000.5
        (er, ev), (sr, sv) = I.body_state("Earth", ep), I.body_state("Sun", ep)
        st = (er + np.array([0.01, 0, 0]) - sr, ev - sv)
        with pytest.raises(Exception):
            I._integrate_assist(ep, [st], [ep + 1.0, ep + 2.0, ep + 3.0])
    finally:
        I.reset_ephem()
