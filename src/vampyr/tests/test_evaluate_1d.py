import numpy as np
import pytest

from vampyr import vampyr1d as vp

prec = 1.0e-6

mra = vp.MultiResolutionAnalysis(box=[-16, 16], order=7)
scaled_box = vp.BoundingBox(
    scale=-2, corner=[-2], nboxes=[4], scaling=[np.pi], pbc=False
)
scaled_mra = vp.MultiResolutionAnalysis(scaled_box, 7)


def gauss(x):
    return np.exp(-0.01 * (x - 0.3) ** 2)


def wave(x):
    return gauss(x) * np.exp(1j * x)


def column(x):
    return np.asarray(x, dtype=float).reshape(-1, 1)


f = vp.ScalingProjector(mra, prec)(lambda r: gauss(r[0]))
g = vp.ComplexScalingProjector(mra, prec)(lambda r: wave(r[0]))
f_scaled = vp.ScalingProjector(scaled_mra, prec)(lambda r: gauss(r[0]))


@pytest.mark.parametrize("tree", [f, g, f_scaled])
def test_same_as_call(tree):
    x = np.random.default_rng(1).uniform(-12, 12, 200)
    values = vp.evaluate(tree, column(x))
    reference = np.array([tree([y]) for y in x])
    assert values.shape == (200,)
    assert values.dtype == reference.dtype
    assert values == pytest.approx(reference, rel=0, abs=1e-12)


def test_function_values():
    x = np.linspace(-15, 15, 101)
    assert vp.evaluate(f, column(x)) == pytest.approx(gauss(x), abs=1e-5)
    assert vp.evaluate(g, column(x)) == pytest.approx(wave(x), abs=1e-5)


@pytest.mark.parametrize("tree", [f, f_scaled])
def test_world_edges_and_box_boundaries(tree):
    world = tree.MRA().world()
    lower, upper = world.lowerBound(0), world.upperBound(0)
    planes = np.linspace(lower, upper, world.size(0) + 1)
    # The numbers next to a plane as well, and a rounding error of a symmetric grid
    x = np.concatenate(
        [planes, np.nextafter(planes, -99), np.nextafter(planes, 99), [-2.2e-16]]
    )
    assert vp.evaluate(tree, column(x)) == pytest.approx(gauss(x), abs=1e-5)
    outside = [lower - 0.01, upper + 0.01, 1.0e300]
    assert np.all(vp.evaluate(tree, column(outside)) == 0.0)


def test_input_forms():
    assert vp.evaluate(f, [[0.5], [1]]).shape == (2,)
    assert vp.evaluate(f, np.zeros((0, 1))).shape == (0,)
    with pytest.raises(ValueError, match="shape"):
        vp.evaluate(f, [0.5, 1.0])
