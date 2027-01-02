"""Tests for the AMDI frozen-orbital helium benchmark (vampyr3d.amdi + amdi_graph)."""

import itertools
import math
import random

import numpy as np
import pytest
from scipy.special import erf

from vampyr import vampyr3d as vp
from vampyr import amdi_graph as ag

KP1_D = 6**3  # order 5


def idx_of(key):
    return vp.NodeIndex(key[0], list(key[1:]))


def table_keys(t):
    return [(int(s),) + tuple(int(x) for x in l) for s, l in zip(t["scale"], t["translation"])]


@pytest.fixture(scope="module")
def mra():
    return vp.MultiResolutionAnalysis(order=5, box=[-20, 20])


@pytest.fixture(scope="module")
def fine(mra):
    """A field with fine detail, off-centre so that no symmetry hides bookkeeping errors."""
    P = vp.ScalingProjector(mra, 1e-6)
    return P(lambda r: np.exp(-4.0 * ((r[0] - 0.31) ** 2 + (r[1] + 0.17) ** 2 + (r[2] - 0.05) ** 2)))


# ---------------------------------------------------------------- layout
def test_block_layout_and_norm_conventions(fine):
    t = vp.amdi.node_table(fine)
    assert t["kp1_d"] == KP1_D and t["n_coefs_per_node"] == 8 * KP1_D
    keys = table_keys(t)
    cn = t["component_norms"]
    flags = t["flags"]
    assert not np.any(flags & ag.FLAG_GEN)
    # every physical node (end nodes included) holds a scaling block and 7 detail blocks
    end = [i for i, f in enumerate(flags) if f & ag.FLAG_END]
    i = end[len(end) // 2]
    node = fine.fetchNode(idx_of(keys[i]))
    c = vp.amdi.node_coefs(fine, idx_of(keys[i]))
    assert len(c) == 8 * KP1_D == node.nCoefs()
    blocks = [np.linalg.norm(c[q * KP1_D:(q + 1) * KP1_D]) for q in range(8)]
    for q in range(8):
        assert node.componentNorm(q) == pytest.approx(blocks[q], rel=1e-12, abs=1e-300)  # a norm, not squared
        assert cn[i, q] == pytest.approx(blocks[q], rel=1e-12, abs=1e-300)
    assert node.waveletNorm() == pytest.approx(sum(b * b for b in blocks[1:]), rel=1e-12)  # sum of squares
    assert node.scalingNorm() == pytest.approx(blocks[0] ** 2, rel=1e-12)
    assert np.sum(cn[i, 1:] ** 2) > 0.0  # end nodes carry details
    # orthonormal physical scaling: root scaling + all details = ||f||^2 = <f,f>
    roots = (flags & ag.FLAG_ROOT) > 0
    assert roots.sum() == fine.nRootNodes() == 8
    sq = np.sum(cn[roots, 0] ** 2) + np.sum(cn[:, 1:] ** 2)
    assert sq == pytest.approx(vp.dot(fine, fine), rel=1e-12)
    assert sq == pytest.approx(fine.squaredNorm(), rel=1e-12)


# ---------------------------------------------------------------- analytic Coulomb
@pytest.mark.parametrize("half_box", [8, 16])
def test_analytic_coulomb_convention(half_box):
    alpha = 1.0
    mra = vp.MultiResolutionAnalysis(order=5, box=[-half_box, half_box])
    prec = 1e-6
    proj = vp.ScalingProjector(mra, prec)
    rho = proj(vp.GaussFunc(beta=alpha, alpha=2.0 * (alpha / np.pi) ** 1.5))
    assert rho.integrate() == pytest.approx(2.0, abs=1e-7)
    P = vp.PoissonOperator(mra, prec)
    v = P((4.0 * np.pi) * rho)
    e = 0.5 * vp.dot(rho, v)
    assert e == pytest.approx(4.0 * math.sqrt(alpha / (2 * np.pi)), abs=2e-6)
    assert v([0.0, 0.0, 0.0]) == pytest.approx(4.0 * math.sqrt(alpha / np.pi), abs=2e-5)
    for r in (0.5, 1.0, 2.5, 5.0):
        assert v([r, 0.0, 0.0]) == pytest.approx(2.0 * erf(math.sqrt(alpha) * r) / r, abs=2e-5)


# ---------------------------------------------------------------- tree / charge
def test_identity_no_prune(fine):
    g = vp.amdi.collapse_families(fine, np.zeros((0, 4), dtype=np.int32))
    assert g.nNodes() == fine.nNodes()
    assert (fine - g).norm() == 0.0
    c = fine.deepCopy()
    assert (fine - c).norm() == 0.0


def test_crop_zero_is_not_identity(fine):
    """Documents the MRCPP behaviour handled by the benchmark's native control."""
    c = fine.deepCopy()
    c.crop(0.0, True)
    assert c.nNodes() == c.nRootNodes()


def test_exact_coarse_polynomial(mra):
    """A polynomial of degree <= order is exactly in every parent space: collapses lose nothing."""
    f = vp.FunctionTree(mra)
    vp.advanced.build_grid(out=f, scales=2)
    vp.advanced.project(prec=-1.0, out=f, inp=lambda r: 0.3 + r[0] - 0.2 * r[1] * r[2] + 0.01 * r[0] ** 2 * r[2] ** 3)
    const = vp.FunctionTree(mra)
    vp.advanced.build_grid(out=const, scales=2)
    vp.advanced.project(prec=-1.0, out=const, inp=lambda r: 1.0)
    for h in (f, const):
        g = ag.BlockGraph(vp.amdi.node_table(h))
        path = ag.rank_collapses(g, eta=1.0)["path"]
        assert len(path) > 0
        parents = np.array([p["parent"] for p in path], dtype=np.int32)
        c = vp.amdi.collapse_families(h, parents)
        assert c.nNodes() < h.nNodes()
        assert (h - c).norm() <= 1e-10 * h.norm()
        assert c.integrate() == pytest.approx(h.integrate(), rel=1e-14)
    assert const.integrate() == pytest.approx(40.0**3, rel=1e-12)


def test_single_and_repeated_collapse(fine):
    n_before = fine.nNodes()
    sq_before = fine.squaredNorm()
    t = vp.amdi.node_table(fine)
    keys = table_keys(t)
    look = {k: i for i, k in enumerate(keys)}
    cn = t["component_norms"]
    g = ag.BlockGraph(t)
    path = ag.rank_collapses(g, eta=1.0, max_merges=40)["path"]
    assert len(path) == 40
    parents = np.array([p["parent"] for p in path], dtype=np.int32)

    # one collapse
    c1 = vp.amdi.collapse_families(fine, parents[:1])
    k = tuple(parents[0])
    ch = [idx_of(k).child(i) for i in range(8)]
    pred = sum(np.sum(cn[look[(c.scale(),) + tuple(c.translation())], 1:] ** 2) for c in ch)
    loss = (fine - c1).squaredNorm()
    assert loss == pytest.approx(pred, rel=1e-9, abs=1e-30)
    assert c1.nNodes() == n_before - 8
    assert c1.nEndNodes() == fine.nEndNodes() - 7
    assert vp.amdi.node_coefs(c1, idx_of(k)) == pytest.approx(vp.amdi.node_coefs(fine, idx_of(k)), abs=0)
    assert c1.fetchNode(idx_of(k)).isEndNode()

    # repeated collapses: loss = sum of independently discarded detail blocks
    cN = vp.amdi.collapse_families(fine, parents)
    pred = 0.0
    for p in parents:
        for c in (idx_of(tuple(p)).child(i) for i in range(8)):
            pred += np.sum(cn[look[(c.scale(),) + tuple(c.translation())], 1:] ** 2)
    assert (fine - cN).squaredNorm() == pytest.approx(pred, rel=1e-8)
    assert sum(p["p2"] for p in path) * g.rho_norm**2 == pytest.approx(pred, rel=1e-10)
    assert cN.nNodes() == n_before - 8 * len(parents)
    st = vp.amdi.storage(cN)
    assert st["n_nodes"] == cN.nNodes() and st["n_gen_nodes"] == 0
    # charge: exactly preserved (root scaling untouched)
    assert abs(cN.integrate() - fine.integrate()) <= 1e-14 * abs(fine.integrate())
    # in-place, one at a time == one call
    cs = fine.deepCopy()
    for p in parents:
        vp.amdi.collapse_families_inplace(cs, p.reshape(1, 4))
        assert abs(cs.integrate() - fine.integrate()) <= 1e-14 * abs(fine.integrate())
    assert (cs - cN).norm() == 0.0
    # == orthogonal projection of the original onto the final tree
    proj = vp.FunctionTree(fine.MRA())
    vp.advanced.copy_grid(proj, cN)
    vp.advanced.add(-1.0, proj, [(1.0, fine)], -1, False)
    assert (proj - cN).norm() <= 1e-12 * fine.norm()
    # input immutable
    assert fine.nNodes() == n_before and fine.squaredNorm() == sq_before
    assert np.array_equal(vp.amdi.node_table(fine)["component_norms"], cn)


def test_invalid_collapse_rejected(fine):
    t = vp.amdi.node_table(fine)
    keys = table_keys(t)
    roots = [k for k, f in zip(keys, t["flags"]) if f & ag.FLAG_ROOT]
    end = [k for k, f in zip(keys, t["flags"]) if f & ag.FLAG_END]
    with pytest.raises(ValueError):
        vp.amdi.collapse_families(fine, np.array([roots[0]], dtype=np.int32))  # grandchildren exist
    with pytest.raises(ValueError):
        vp.amdi.collapse_families(fine, np.array([end[0]], dtype=np.int32))  # leaf
    with pytest.raises(ValueError):
        vp.amdi.collapse_families(fine, np.array([[30, 0, 0, 0]], dtype=np.int32))  # absent
    assert not vp.amdi.is_collapsible(fine, idx_of(roots[0]))


def test_native_crop_charge(fine):
    for tol in (1e-2, 1e-4, 1e-6):
        c = fine.deepCopy()
        c.crop(tol, True)
        assert abs(c.integrate() - fine.integrate()) <= 1e-14 * abs(fine.integrate())


# ---------------------------------------------------------------- graph
def synthetic_table(seed=0, ties=False, zero=False):
    """root (0;0,0,0) -> 8 children; three of them refined once more; one grandchild refined again."""
    rng = np.random.default_rng(seed)
    keys = [(0, 0, 0, 0)]
    for c in range(8):
        keys.append((1, c & 1, (c >> 1) & 1, (c >> 2) & 1))
    refine = [keys[1], keys[2], keys[6]]
    for p in refine:
        for c in range(8):
            keys.append((2, 2 * p[1] + (c & 1), 2 * p[2] + ((c >> 1) & 1), 2 * p[3] + ((c >> 2) & 1)))
    gp = keys[9 + 3]
    for c in range(8):
        keys.append((3, 2 * gp[1] + (c & 1), 2 * gp[2] + ((c >> 1) & 1), 2 * gp[3] + ((c >> 2) & 1)))
    kset = set(keys)
    n = len(keys)
    flags = np.zeros(n, dtype=np.int32)
    for i, k in enumerate(keys):
        has_child = (k[0] + 1, 2 * k[1], 2 * k[2], 2 * k[3]) in kset
        flags[i] = ag.FLAG_BRANCH if has_child else ag.FLAG_END
        if k[0] == 0:
            flags[i] |= ag.FLAG_ROOT
    norms = np.abs(rng.normal(size=(n, 8))) * np.array([10.0 ** -k[0] for k in keys])[:, None]
    if ties:
        norms[:, 1:] = 0.1
    if zero:
        norms[:, 1:] = 0.0
    return {
        "scale": np.array([k[0] for k in keys]),
        "translation": np.array([k[1:] for k in keys]),
        "flags": flags,
        "component_norms": norms,
        "kp1_d": 1,
    }


def permute_table(t, perm):
    return {k: (v[perm] if isinstance(v, np.ndarray) else v) for k, v in t.items()}


@pytest.mark.parametrize("seed", [0, 1, 2])
def test_crossing_edge_identity(seed):
    g = ag.BlockGraph(synthetic_table(seed))
    elig = g.eligible_parents()
    assert len(elig) >= 3
    for p in elig:
        Lf, Lc, x = ag.explicit_laplacians(g, p)
        diff = (Lf - Lc) @ x
        _, d2 = g.scores(p)
        assert d2 == pytest.approx(float(diff @ diff), rel=1e-12, abs=1e-30)
    # also after some collapses (boundaries change)
    ag.rank_collapses(g, eta=1.0, max_merges=2)
    for p in g.eligible_parents():
        Lf, Lc, x = ag.explicit_laplacians(g, p)
        diff = (Lf - Lc) @ x
        assert g.scores(p)[1] == pytest.approx(float(diff @ diff), rel=1e-12, abs=1e-30)


@pytest.mark.parametrize("eta", [0.0, 1.0, 30.0])
def test_incremental_equals_full_rebuild(eta):
    t = synthetic_table(3)
    inc = ag.rank_collapses(ag.BlockGraph(t), eta=eta)["path"]
    full = ag.rank_full_rebuild(ag.BlockGraph(t), eta=eta)
    assert [p["parent"] for p in inc] == [p["parent"] for p in full]
    assert len(inc) == 5  # 4 refined families + root family, all eventually collapsible


def test_incremental_equals_full_rebuild_real_tree(fine):
    t = vp.amdi.node_table(fine)
    for eta in (0.0, 1.0):
        inc = ag.rank_collapses(ag.BlockGraph(t), eta=eta, max_merges=60)["path"]
        full = ag.rank_full_rebuild(ag.BlockGraph(t), eta=eta, max_merges=60)
        assert [p["parent"] for p in inc] == [p["parent"] for p in full]


def test_eta_zero_is_detail_norm_ranking():
    t = synthetic_table(4)
    g = ag.BlockGraph(t)
    path = ag.rank_collapses(g, eta=0.0)["path"]
    for p in path:
        assert p["score"] == pytest.approx(math.sqrt(p["p2"]), rel=1e-14)
    # oracle: greedy by children detail-norm sum among currently eligible families
    g2 = ag.BlockGraph(t)
    seq = []
    while True:
        el = g2.eligible_parents()
        if not el:
            break
        p = min(el, key=lambda q: (np.sum(g2.r[g2.children[q]] ** 2), g2.tie_key(q)))
        g2.collapse(p)
        seq.append(g2.keys[p])
    assert [p["parent"] for p in path] == seq


@pytest.mark.parametrize("ties", [False, True])
def test_permutation_independent_ties(ties):
    t = synthetic_table(5, ties=ties)
    ref = [p["parent"] for p in ag.rank_collapses(ag.BlockGraph(t), eta=1.0)["path"]]
    rng = np.random.default_rng(9)
    for _ in range(5):
        perm = rng.permutation(len(t["scale"]))
        got = [p["parent"] for p in ag.rank_collapses(ag.BlockGraph(permute_table(t, perm)), eta=1.0)["path"]]
        assert got == ref
    if ties:
        # equal amplitudes and eta=0: all scores tie; finer level first, then lexicographic translation
        p0 = [p["parent"] for p in ag.rank_collapses(ag.BlockGraph(t), eta=0.0)["path"]]
        assert p0[0] == (2, 1, 1, 0)  # the only eligible scale-2 parent
        assert p0[1:3] == [(1, 0, 0, 0), (1, 1, 0, 0)]  # then scale-1 parents in translation order
        for _ in range(3):
            perm = rng.permutation(len(t["scale"]))
            assert [p["parent"] for p in ag.rank_collapses(ag.BlockGraph(permute_table(t, perm)), eta=0.0)["path"]] == p0


def test_all_zero_details():
    t = synthetic_table(6, zero=True)
    g = ag.BlockGraph(t)
    assert g.all_zero and g.sigma == 0.0
    path = ag.rank_collapses(g, eta=1.0)["path"]
    assert all(p["score"] == 0.0 and p["d2"] == 0.0 for p in path)


def test_graph_deterministic_on_tree(fine):
    t = vp.amdi.node_table(fine)
    a = ag.rank_collapses(ag.BlockGraph(t), eta=1.0, max_merges=100)
    b = ag.rank_collapses(ag.BlockGraph(t), eta=1.0, max_merges=100)
    assert a["path"] == b["path"]
    # sigma convention: 90th percentile of positive amplitudes on the initial tree
    g = ag.BlockGraph(t)
    assert g.sigma == pytest.approx(np.percentile(g.a[g.a > 0], 90))
    assert g.rho_norm == pytest.approx(fine.norm(), rel=1e-12)


# ---------------------------------------------------------------- end-to-end
def test_end_to_end_quick(tmp_path):
    from vampyr import amdi_helium as ah

    over = {"scf_prec": 1e-3, "prod_prec": 1e-5, "eps_poisson": 1e-4, "native_tols": [1e-2, 1e-4], "per_decade": 0.5,
            "final_repeats": 1, "warmup": 0, "budgets": [1e-2, 1e-3]}
    meta = ah.run_benchmark("smoke", tmp_path, over)
    assert meta["reference_valid"]
    assert abs(meta["identity_check"]["diff"]) <= 1e-12
    assert abs(meta["identity_check"]["native0_minus_ref"]) <= 1e-12
    raw = (tmp_path / "raw_sweep.csv").read_text().splitlines()
    methods = {line.split(",")[0] for line in raw[1:]}
    assert methods == {"native", "amdi", "normonly"}
    assert (tmp_path / "matched_budgets.csv").exists()
    assert (tmp_path / "error_vs_runtime.png").exists()
