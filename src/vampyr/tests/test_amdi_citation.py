"""Tests for the AMDI citation notice: once per process, on stderr, only for graph-guided use."""

import io
import json
import os
import subprocess
import sys

import pytest

import vampyr
from vampyr import amdi_citation as ac

# the installed/build package directory (not resolved: its .py files are symlinks to the source tree)
PKG_PARENT = os.path.dirname(os.path.dirname(os.path.abspath(vampyr.__file__)))

EXPECTED = """\
You used the AMDI algorithm. Please cite the following paper:

Christian Tantardini, Stig Rune Jensen, Roberto Di Remigio Eikås, and Joakim Henrik Beck.
State-Dependent Diffusion Operators on Adaptive Multiresolution Trees.
arXiv preprint arXiv:2610.01809 [math.NA] (2026).
URL: https://arxiv.org/abs/2610.01809
DOI: https://doi.org/10.48550/arXiv.2610.01809
Corresponding author: Christian Tantardini <christiantantardini@ymail.com>
"""

# small two-Gaussian density shared by the subprocess scripts
PRELUDE = """
import json, sys
import numpy as np
from vampyr import vampyr3d as vp
from vampyr import amdi_graph as ag
mra = vp.MultiResolutionAnalysis(order=5, box=[-20, 20])
P = vp.ScalingProjector(mra, 1e-4)
rho = P(lambda r: np.exp(-3.0 * ((r[0] - 0.21) ** 2 + (r[1] + 0.13) ** 2 + r[2] ** 2))
        + 0.5 * np.exp(-1.0 * ((r[0] + 1.1) ** 2 + r[1] ** 2 + (r[2] - 0.4) ** 2)))
def graph():
    return ag.BlockGraph(vp.amdi.node_table(rho), rho_norm=rho.norm())
"""


def run(code, *args):
    env = dict(os.environ, PYTHONPATH=PKG_PARENT, PYTHONIOENCODING="utf-8", OMP_NUM_THREADS="1")
    p = subprocess.run([sys.executable, *args] if not code else [sys.executable, "-c", PRELUDE + code],
                       capture_output=True, text=True, encoding="utf-8", env=env)
    assert p.returncode == 0, p.stderr
    return p.stdout, p.stderr


def test_amdi_citation_text():
    assert ac.CITATION_NOTICE == EXPECTED
    assert "Eikås" in ac.CITATION_NOTICE
    assert ac.CITATION_NOTICE.endswith("\n") and not ac.CITATION_NOTICE.endswith("\n\n")


def test_amdi_citation_helper_prints_once(monkeypatch):
    monkeypatch.setattr(ac, "_shown", False)
    buf = io.StringIO()
    assert ac.notify_amdi_use(buf) is True
    assert ac.notify_amdi_use(buf) is False
    assert buf.getvalue() == EXPECTED


def test_amdi_citation_graph_guided_once_on_stderr():
    out, err = run("""
for _ in range(2):  # repeated public API use: one notice in total
    res = ag.rank_collapses(graph(), eta=1.0, max_merges=20)
    print(json.dumps({"n_merges": len(res["path"]), "eta": res["eta"]}))
ag.rank_full_rebuild(graph(), eta=1.0, max_merges=3)
""")
    assert err == EXPECTED
    lines = out.splitlines()
    assert [json.loads(l) for l in lines] == [{"n_merges": 20, "eta": 1.0}] * 2  # stdout unchanged


def test_amdi_citation_silent_for_import_native_and_norm_only():
    out, err = run("""
from vampyr import amdi_helium as ah, amdi_gaussians as gs, amdi_divergence as dv, amdi_memory as am
from vampyr import amdi_citation
res = ag.rank_collapses(graph(), eta=0.0, max_merges=20)
ag.rank_full_rebuild(graph(), eta=0.0, max_merges=3)
c, _ = ah.native_candidate(rho, 1e-3)
c, _ = ah.amdi_candidate(rho, 0.0, 10)
c, _ = ah.amdi_candidate(rho, 1.0, 0)  # no ranking performed
_, Vx, _ = gs.coulomb_guide(rho, 1e-3, 1e-3)
g = graph()
gs.rank_coulomb(g, gs.node_detail_products(rho, Vx, g), False, max_merges=5)
print(len(res["path"]))
""")
    assert err == ""
    assert out == "20\n"


@pytest.mark.parametrize("module", ["vampyr.amdi_helium", "vampyr.amdi_gaussians", "vampyr.amdi_divergence",
                                    "vampyr.amdi_memory"])
def test_amdi_citation_help_is_silent(module):
    out, err = run(None, "-m", module, "--help")
    assert "Please cite" not in out + err
    assert err == ""


def test_amdi_citation_mixed_run_prints_at_graph_arm():
    out, err = run("""
from vampyr import amdi_helium as ah, amdi_gaussians as gs
ah.native_candidate(rho, 1e-3)
ah.amdi_candidate(rho, 0.0, 10)
sys.stderr.write("norm-only arm done\\n")
ah.amdi_candidate(rho, 1.0, 10)
ah.amdi_candidate(rho, 1.0, 12)
_, Vx, _ = gs.coulomb_guide(rho, 1e-3, 1e-3)
g = graph()
gs.rank_coulomb(g, gs.node_detail_products(rho, Vx, g), True, max_merges=5)
print("done")
""")
    assert err == "norm-only arm done\n" + EXPECTED
    assert out == "done\n"


@pytest.mark.parametrize("call", [
    "from vampyr import amdi_divergence as dv; dv.state_ranking(graph())",
    "from vampyr import amdi_gaussians as gs\n_, Vx, _ = gs.coulomb_guide(rho, 1e-3, 1e-3)\ng = graph()\n"
    "gs.rank_coulomb(g, gs.node_detail_products(rho, Vx, g), True, max_merges=5)\n"
    "gs.rank_coulomb(g, gs.node_detail_products(rho, Vx, g), True, max_merges=5)",
])
def test_amdi_citation_independent_graph_selectors(call):
    out, err = run(call)
    assert err == EXPECTED
    assert out == ""


def test_amdi_citation_memory_driver_shows_worker_notice_once(tmp_path, monkeypatch, capsys):
    """Workers run with captured output: the driver shows one notice for the amdi arm, RESULT lines unchanged."""
    from vampyr import amdi_memory as am

    monkeypatch.setattr(ac, "_shown", False)
    configs = [("native", 1e-3), ("normonly", 10), ("amdi", 10), ("amdi", 20)]
    (tmp_path / "final_timing.json").write_text(json.dumps([{"method": m, "param": p} for m, p in configs]))
    calls = []

    def fake_run(cmd, **kw):
        method, param = cmd[-2], cmd[-1]
        calls.append(method)
        # the worker's own notice goes to its captured stderr; the driver never relays it
        r = {"method": method, "param": param, "E": 0.0, "dE": 0.0, "rss_baseline": 0, "rss_after_candidate": 0,
             "rss_after_poisson": 0, "peak_increment_candidate": 0, "peak_increment_total": 0, "cand_nodes": 8,
             "V_nodes": 8, "cand_chunk_bytes": 0, "rho0_nodes": 8}
        stderr = EXPECTED if method == "amdi" else ""
        return subprocess.CompletedProcess(cmd, 0, stdout="RESULT " + json.dumps(r) + "\n", stderr=stderr)

    monkeypatch.setattr(am.subprocess, "run", fake_run)
    rows = am.driver(tmp_path, repeats=2)
    cap = capsys.readouterr()
    assert calls == ["native", "native", "normonly", "normonly", "amdi", "amdi", "amdi", "amdi"]
    assert [r["method"] for r in rows] == [m for m, _ in configs]
    assert cap.err == EXPECTED
    assert "Please cite" not in cap.out
