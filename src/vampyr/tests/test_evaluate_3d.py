import threading

import numpy as np
import pytest

from vampyr import InterpolatingBasis
from vampyr import vampyr2d as vp2
from vampyr import vampyr3d as vp

prec = 1.0e-5
center, alpha = np.array([0.3, -0.2, 0.1]), np.array([1.0, 2.0, 3.0])

mra = vp.MultiResolutionAnalysis(box=[-20, 20], order=5)


def gauss(r):
    """Different in each direction, so that swapped coordinates show."""
    r = np.asarray(r)
    dim = r.shape[-1]
    return np.exp(-np.sum(alpha[:dim] * (r - center[:dim]) ** 2, axis=-1))


def points(n, dim=3):
    return center[:dim] + np.random.default_rng(1).normal(size=(n, dim))


f = vp.ScalingProjector(mra, prec)(lambda r: float(gauss(r)))


def test_same_as_call():
    r = points(100)
    g = f * (1.0 + 2.0j)
    before = f.nNodes(), f.nEndNodes(), f.squaredNorm()
    for tree in (f, g):
        reference = np.array([tree(x) for x in r])
        assert vp.evaluate(tree, r) == pytest.approx(reference, rel=0, abs=1e-12)
    assert (f.nNodes(), f.nEndNodes(), f.squaredNorm()) == before
    assert vp.evaluate(f, r) == pytest.approx(gauss(r), abs=1e-3)


def test_two_dimensions():
    mra2 = vp2.MultiResolutionAnalysis(box=[-20, 20], order=5)
    f2 = vp2.ScalingProjector(mra2, prec)(lambda r: float(gauss(r)))
    r = points(100, 2)
    reference = np.array([f2(x) for x in r])
    assert vp2.evaluate(f2, r) == pytest.approx(reference, rel=0, abs=1e-12)


@pytest.mark.parametrize(
    "scale, corner, nboxes, scaling",
    [
        (-2, [-1, -1, -1], [2, 2, 2], [1.0, 1.0, 1.0]),
        (0, [-2, -2, -2], [4, 4, 4], [2.0, 2.0, 2.0]),
        (-3, [-1, -1, -1], [2, 2, 2], [0.5, 0.5, 0.5]),
        (-1, [-1, -2, -3], [2, 4, 6], [1.0, np.pi, 0.7]),
    ],
)
def test_no_false_zeros(scale, corner, nboxes, scaling):
    """Lines through the whole world, both faces included, for any scaling."""
    box = vp.BoundingBox(scale, corner, nboxes, scaling)
    world = vp.MultiResolutionAnalysis(box, InterpolatingBasis(5), 20)
    wide = vp.GaussFunc(beta=0.02, alpha=1.0, position=center)
    tree = vp.ScalingProjector(world, prec)(wide)
    lower, upper = np.array(box.lowerBounds()), np.array(box.upperBounds())
    lines = []
    for n in range(11, 60):
        steps = np.arange(n)[:, None] * ((upper - lower) / (n - 1))
        lines.append(lower + steps)
        lines.append(lower + steps * [1, 0.3, 0.6])
    r = np.vstack(lines)
    exact = np.exp(-0.02 * np.sum((r - center) ** 2, axis=1))
    assert vp.evaluate(tree, r) == pytest.approx(exact, abs=1e-4)


@pytest.mark.parametrize("max_depth", [0, 3])
def test_depth_limit(max_depth):
    """End nodes at the depth limit are split, too."""
    box = vp.BoundingBox(-1, [-1] * 3, [2] * 3, [1.0] * 3)
    coarse = vp.MultiResolutionAnalysis(box, InterpolatingBasis(5), max_depth)
    narrow = vp.GaussFunc(beta=30.0, alpha=1.0, position=center)
    tree = vp.ScalingProjector(coarse, 1.0e-7)(narrow)
    r = center + 0.2 * np.random.default_rng(2).normal(size=(100, 3))
    reference = np.array([tree(x) for x in r])
    assert vp.evaluate(tree, r) == pytest.approx(reference, rel=0, abs=1e-12)


def test_tree_deeper_than_world(tmp_path):
    f.saveTree(str(tmp_path / "f"))
    small = vp.FunctionTree(
        vp.MultiResolutionAnalysis(box=[-20, 20], order=5, max_depth=2)
    )
    small.loadTree(str(tmp_path / "f"))
    with pytest.raises(ValueError, match="max_depth"):
        vp.evaluate(small, points(1))


def test_second_thread():
    """Another Python thread may use the same tree at the same time."""
    r = points(2000)
    reference = vp.evaluate(f, r)
    results = []
    thread = threading.Thread(
        target=lambda: results.extend(vp.evaluate(f, r) for _ in range(20))
    )
    thread.start()
    while thread.is_alive():
        f(r[0])
    thread.join()
    assert len(results) == 20
    assert all(np.array_equal(x, reference) for x in results)


def test_errors():
    good = points(2)
    for bad in (
        good[0],
        good[:, :2],
        good[..., None],
        [[0, 0, np.nan]],
        [[0, np.inf, 0]],
    ):
        with pytest.raises(ValueError, match="points"):
            vp.evaluate(f, bad)
    for tree in (vp.FunctionTree(mra), vp.ComplexFunctionTree(mra)):
        with pytest.raises(ValueError, match="no coefficients"):
            vp.evaluate(tree, good)
    periodic = vp.BoundingBox(0, [0] * 3, [1] * 3, [1.0] * 3, True)
    tree = vp.ZeroTree(vp.MultiResolutionAnalysis(periodic, 5))
    with pytest.raises(ValueError, match="periodic"):
        vp.evaluate(tree, good)
