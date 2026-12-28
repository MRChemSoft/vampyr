"""Tests for the AMDI follow-up diagnostics (divergence instrumentation, two-Gaussian model, Coulomb indicator)."""

import json
import shutil
from pathlib import Path

import numpy as np
import pytest

from vampyr import vampyr3d as vp
from vampyr import amdi_graph as ag
from vampyr import amdi_divergence as dv
from vampyr import amdi_gaussians as gs


@pytest.fixture(scope="module")
def mra():
    return vp.MultiResolutionAnalysis(order=5, box=[-20, 20])


def test_choice_independent_of_enumeration_order(mra):
    r = dv.order_independence_check(mra, n_steps=15, n_perm=3)
    assert r["identical"] and r["n_steps"] == 15


def test_symmetry_images():
    im = dv.symmetry_images((3, 1, -1, -3), "Oh")
    assert len(im) == 48
    assert (3, -2, -1, -3) in im  # x reflection: l -> -l-1
    assert (3, -1, 1, -3) in im  # axis swap
    assert dv.symmetry_images((-4, -1, -1, -1), "Oh") == {(-4,) + t for t in [(a, b, c) for a in (-1, 0) for b in (-1, 0) for c in (-1, 0)]}


def test_symmetry_group_is_explicit():
    # the group comes from the input of each run, never from a previous call in the same process
    assert dv.symmetry_group_for(None) == "Oh"
    assert dv.symmetry_group_for("G0") == "C4v_x"
    assert dv.symmetry_group_for("G1") == "none"
    assert dv.symmetry_group_for(None) == "Oh"
    assert len(dv.symmetry_images((3, 1, -1, -3), "C4v_x")) == 8
    assert dv.symmetry_images((3, 1, -1, -3), "none") == {(3, 1, -1, -3)}
    with pytest.raises(TypeError):
        dv.symmetry_images((3, 1, -1, -3))


def test_resolution_criterion_without_tight_precision():
    assert dv.resolved(4.4e-16, None, 1e-12) == (None, None)  # combined criterion not evaluated
    assert dv.resolved(2.2e-16, 0.0, 0.0) == (True, 0.0)  # why the roundoff term is needed
    assert dv.resolved(2.2e-16, 0.0, 1.4e-12)[0] is False
    assert dv.exceeds_roundoff(1e-11, 1e-12) and not dv.exceeds_roundoff(1e-12, 1e-12)
    assert dv.verdict(None) == "not evaluated"


def test_percentile_rank():
    assert list(gs.percentile_rank(np.array([5.0]))) == [0.0]
    assert np.allclose(gs.percentile_rank(np.array([1.0, 3.0, 2.0])), [0.0, 1.0, 0.5])
    assert np.allclose(gs.percentile_rank(np.array([0.0, 0.0, 1.0])), [0.25, 0.25, 1.0])


def test_two_gaussian_analytic_values():
    a = gs.analytic_checks()
    assert a["ok"]
    assert gs.E_exact(2.0) == pytest.approx(1.5503061331807837, abs=1e-15)
    assert gs.E_exact(4.0) == pytest.approx(1.329938742365447, abs=1e-15)
    R = gs.centres(2.0, (1, 0, 0))
    assert gs.V_exact(R[0], R)[0] == pytest.approx(2 * np.sqrt(4 / np.pi) + gs.erf(np.sqrt(0.5) * 2.0) / 2.0, rel=1e-14)


def test_two_gaussian_projection_charge(mra):
    rho = gs.project_density(mra, gs.centres(2.0, gs.U_OBL), 1e-5)
    assert abs(rho.integrate() - 2.0) < 1e-8


def test_coulomb_local_product_equals_full_dot(mra):
    rho = gs.project_density(mra, gs.centres(2.0, (1, 0, 0)), 1e-4)
    Vg, Vx, _ = gs.coulomb_guide(rho, 1e-3, 1e-3)
    g = ag.BlockGraph(vp.amdi.node_table(rho), rho_norm=rho.norm())
    cj = gs.node_detail_products(rho, Vx, g)
    elig = g.eligible_parents()
    assert len(elig) >= 4
    for p in elig[:: max(1, len(elig) // 6)]:
        rm = vp.amdi.collapse_families(rho, np.array([g.keys[p]], dtype=np.int32))
        d = rm - rho
        local = gs.family_linear_term(g, cj, p)
        assert local == pytest.approx(vp.dot(Vx, d), rel=1e-9, abs=1e-15)
        assert local == pytest.approx(vp.dot(Vg, d), rel=1e-9, abs=1e-15)


def test_coulomb_local_product_positive_control(mra):
    """Guide = density itself: <rho, rho_m - rho> = -||rho_m - rho||^2 for an orthogonal family collapse."""
    rho = gs.project_density(mra, gs.centres(2.0, (1, 0, 0)), 1e-4)
    rx = rho + 0.0 * rho
    g = ag.BlockGraph(vp.amdi.node_table(rho), rho_norm=rho.norm())
    cj = gs.node_detail_products(rho, rx, g)
    elig = g.eligible_parents()
    # the family with the largest removed detail: certainly non-zero
    p = max(elig, key=lambda q: float(np.sum(g.a[g.children[q]] ** 2)))
    d = vp.amdi.collapse_families(rho, np.array([g.keys[p]], dtype=np.int32)) - rho
    local = gs.family_linear_term(g, cj, p)
    dn2 = d.squaredNorm()
    assert dn2 > 1e-10  # ~1e-9 here: six orders above the absolute tolerance of the zero-product test
    assert local < 0
    assert local == pytest.approx(-dn2, rel=1e-9)
    assert local == pytest.approx(vp.dot(rho, d), rel=1e-9)


@pytest.mark.parametrize("use_graph", [False, True])
def test_coulomb_ranking_deterministic(mra, use_graph):
    rho = gs.project_density(mra, gs.centres(2.0, (1, 0, 0)), 1e-4)
    _, Vx, _ = gs.coulomb_guide(rho, 1e-3, 1e-3)
    paths = []
    for _ in range(2):
        g = ag.BlockGraph(vp.amdi.node_table(rho), rho_norm=rho.norm())
        cj = gs.node_detail_products(rho, Vx, g)
        paths.append([p["parent"] for p in gs.rank_coulomb(g, cj, use_graph, max_merges=30)["path"]])
    assert paths[0] == paths[1] and len(paths[0]) == 30
    # every accepted family was eligible: the in-place collapse validates the whole sequence
    vp.amdi.collapse_families(rho, np.array(paths[0], dtype=np.int32))


def test_divergence_and_benchmark_share_the_gaussian_input():
    """The phase-3 check (amdi_divergence --gaussian) and the benchmark build the same seeded density."""
    over = {"proj_prec": 1e-4, "eps_poisson": 1e-4}
    cfg = dict(gs.PRESETS["smoke"], **over)
    ref_b, val_b = gs.prepare_geometry("G0", cfg)
    ref_d, chk = dv.gaussian_reference("G0", mode="smoke", overrides=over)
    assert gs.keyset(ref_b["rho0"]) == gs.keyset(ref_d["rho0"])
    assert (ref_b["rho0"] - ref_d["rho0"]).norm() == 0.0
    assert chk["validation"]["rho0_counts"] == val_b["rho0_counts"]
    assert abs(val_b["N0"] - 2.0) <= cfg["charge_tol"]


# ---- resumable identity pass (no MRCPP measurement: the per-state measurement is replaced by a stub)
def _fake_identity_rows(k, alts, tags, value):
    return [{"k": k, "alternative": t, "parent": list(a), "drho_norm": 1.0, "lin_grid_main": value + i, "quad_grid_main": 0.0,
             "lin_grid_tight": value + i, "quad_grid_tight": 0.0, "dE_identity_grid_main": value + i,
             "dE_identity_grid_tight": value + i, "Kd_nodes_main": 8, "Kd_nodes_tight": 8, "VT_grid_nodes_main": 8,
             "VT_grid_nodes_tight": 8} for i, (t, a) in enumerate(zip(tags, alts))]


def _stub_identity(monkeypatch, E_ref, counter):
    def fake_pass(ref, path0, k, alts, tags, ops):
        counter.append(k)
        return _fake_identity_rows(k, alts, tags, 1e-18 * len(counter))

    monkeypatch.setattr(dv, "identity_pass", fake_pass)
    monkeypatch.setattr(dv, "load_reference", lambda d: ({"E_ref": E_ref, "cfg": {"eps_poisson": 1e-6}, "P": None, "mra": None}, {}))
    monkeypatch.setattr(dv.vp, "PoissonOperator", lambda *a: None)


def _toy_first_pass(d):
    d.mkdir()
    states = [{"k": i, "c0": [2, i, 0, 0]} for i in range(4)]
    alts = [{"k": k, "alternative": t, "parent": [3, k, j, 0]} for k in (0, 2) for j, t in enumerate(("eta0", "eta1", "q25"))]
    (d / "states.json").write_text(json.dumps(states))
    (d / "alternatives.json").write_text(json.dumps(alts))
    (d / "metadata.json").write_text(json.dumps({"reference_check": {"E_ref": 2.0, "counts": {"n_nodes": 8}}, "eps_main": 1e-6, "eps_tight": 1e-7}))
    (d / "divergence.md").write_text("# toy\n")


def test_identity_pass_resumes_without_losing_states(tmp_path, monkeypatch):
    import csv

    d = tmp_path / "div"
    _toy_first_pass(d)
    calls = []
    _stub_identity(monkeypatch, 2.0, calls)
    dv.run_identity_pass("unused", d, only_states=[0])
    dv.run_identity_pass("unused", d, only_states=[2])
    rows = list(csv.DictReader(open(d / "identity_on_grid.csv")))
    assert sorted({int(r["k"]) for r in rows}) == [0, 2] and len(rows) == 6
    first_k0 = [r for r in rows if r["k"] == "0"]
    # repeating a state replaces it: still one copy per (state, candidate)
    dv.run_identity_pass("unused", d, only_states=[0])
    rows = list(csv.DictReader(open(d / "identity_on_grid.csv")))
    assert len(rows) == 6 and len({(r["k"], r["alternative"]) for r in rows}) == 6
    assert [r for r in rows if r["k"] == "0"] != first_k0  # the new measurement replaced the old one
    assert calls == [0, 2, 0]
    assert len(list(csv.DictReader(open(d / "identity_pairs.csv")))) == 4
    assert not list(d.glob("*.tmp")) and not list((d / "identity_states").glob("*.tmp"))


def test_identity_pass_refuses_incompatible_states(tmp_path, monkeypatch):
    d = tmp_path / "div"
    _toy_first_pass(d)
    _stub_identity(monkeypatch, 2.0, [])
    dv.run_identity_pass("unused", d, only_states=[0])
    # a stored state computed with another tight precision is not aggregated with the new ones
    with pytest.raises(RuntimeError):
        dv.run_identity_pass("unused", d, only_states=[2], eps_tight_factor=0.5)
    # a different input energy is refused before any measurement
    _stub_identity(monkeypatch, 2.0 + 1e-15, [])
    with pytest.raises(RuntimeError):
        dv.run_identity_pass("unused", d, only_states=[2])


def test_identity_pass_keeps_archived_helium_rows(tmp_path, monkeypatch):
    """The archived k=0 rows (written before per-state files existed) survive a later pass on another state."""
    import csv

    src = Path(dv.__file__).resolve().parents[2] / "benchmarks" / "amdi_helium" / "results" / "divergence"
    if not (src / "identity_on_grid.csv").exists():
        pytest.skip("archived helium divergence results not available")
    d = tmp_path / "divergence"
    shutil.copytree(src, d)
    before = list(csv.DictReader(open(d / "identity_on_grid.csv")))
    E_ref = json.loads((d / "metadata.json").read_text())["reference_check"]["E_ref"]
    _stub_identity(monkeypatch, E_ref, [])
    dv.run_identity_pass("unused", d, only_states=[288])
    after = list(csv.DictReader(open(d / "identity_on_grid.csv")))
    k0 = [r for r in after if r["k"] == "0"]
    assert len(k0) == len(before)
    key = lambda r: r["alternative"]
    for a, b in zip(sorted(before, key=key), sorted(k0, key=key)):
        for col in before[0]:
            if col == "parent":
                assert a[col].replace(" ", "") .strip("()[]") == b[col].replace(" ", "").strip("()[]")
            else:
                assert float(a[col]) == float(b[col]) if col not in ("alternative",) else a[col] == b[col]
    assert {r["k"] for r in after} == {"0", "288"}


# ---- independent CSV verification of the archived two-Gaussian run (on a temporary copy)
def _verify(tmp_path, data):
    import subprocess
    import sys

    script = Path(dv.__file__).resolve().parents[2] / "benchmarks" / "amdi_gaussians" / "verify_full.py"
    return subprocess.run([sys.executable, str(script), str(data), str(tmp_path / "out")], capture_output=True, text=True)


def _archive_copy(tmp_path):
    src = Path(dv.__file__).resolve().parents[2] / "benchmarks" / "amdi_gaussians" / "results" / "full"
    if not (src / "G3" / "raw_sweep.csv").exists():
        pytest.skip("archived two-Gaussian results not available")
    d = tmp_path / "full"
    shutil.copytree(src, d, ignore=shutil.ignore_patterns("*.png", "*.pdf", "verification"))
    return d


def _rewrite_csv(path, fn):
    import csv

    with open(path, newline="") as fh:
        rows = list(csv.DictReader(fh))
        fields = list(rows[0].keys())
    rows = fn(rows)
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)


def test_verify_full_accepts_archive(tmp_path):
    r = _verify(tmp_path, _archive_copy(tmp_path))
    assert r.returncode == 0, r.stderr
    assert json.loads((tmp_path / "out" / "verification.json").read_text())["ok"]


def test_verify_full_rejects_missing_row(tmp_path):
    d = _archive_copy(tmp_path)
    _rewrite_csv(d / "G2" / "same_size.csv", lambda rows: [x for x in rows if x["n_nodes"] != "136"])
    r = _verify(tmp_path, d)
    assert r.returncode == 1
    assert "expected level missing" in r.stderr


def test_verify_full_rejects_altered_value(tmp_path):
    d = _archive_copy(tmp_path)

    def alter(rows):
        for x in rows:
            if x["n_nodes"] == "224":
                x["amdi_V_rms_seg"] = repr(float(x["amdi_V_rms_seg"]) * (1 + 1e-12))
        return rows

    _rewrite_csv(d / "G3" / "same_size.csv", alter)
    r = _verify(tmp_path, d)
    assert r.returncode == 1
    assert "differs from raw_sweep" in r.stderr


def test_report_refuses_incompatible_runs(tmp_path):
    """Geometries computed with different configurations are not aggregated into one summary."""
    res = Path(dv.__file__).resolve().parents[2] / "benchmarks" / "amdi_gaussians" / "results"
    if not (res / "full" / "G0" / "metadata.json").exists() or not (res / "smoke" / "G1" / "metadata.json").exists():
        pytest.skip("archived two-Gaussian results not available")
    d = tmp_path / "mixed"
    d.mkdir()
    shutil.copytree(res / "full" / "G0", d / "G0")
    shutil.copytree(res / "smoke" / "G1", d / "G1")
    with pytest.raises(RuntimeError, match="different configurations"):
        gs.report(d)
    assert gs.check_compatible(res / "full", ["G0", "G1", "G2", "G3"])["final_repeats"] == 5
    assert gs.check_compatible(res / "smoke", ["G0", "G1", "G2", "G3"])["final_repeats"] == 2


def test_public_paths():
    import os
    import sys

    from vampyr import amdi_helium as ah

    home = os.path.expanduser("~")
    x = ah.public_paths({"a": [sys.prefix + "/bin/python", home + "/x"], "n": 3})
    assert x == {"a": ["<python-env>/bin/python", "~/x"], "n": 3}
