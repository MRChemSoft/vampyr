import os
import re
import sys
import types

import numpy as np
import pytest

import vampyr
from vampyr import vampyr3d as vp

prec = 1.0e-6
center, alpha = np.array([0.3, -0.2, 0.1]), np.array([0.4, 0.7, 1.1])
water = [(8, (0.0, 0.0, 0.22)), (1, (0.0, 1.43, -0.89)), (1, (0.0, -1.43, -0.89))]
# Skewed, three different numbers of points, the last one not divisible by 6
skewed = dict(
    origin=[-3.0, -2.5, -2.0],
    vectors=[[6, 0.5, 0], [0, 5, 0.7], [0.3, 0, 4]],
    npts=[7, 9, 11],
)
small = dict(origin=[0, 0, 0], vectors=np.eye(3), npts=[3, 2, 2])

mra = vp.MultiResolutionAnalysis(box=[-20, 20], order=5)


def gauss(r):
    """Different in each direction, so that swapped axes show."""
    return np.exp(-np.sum(alpha * (np.asarray(r) - center) ** 2, axis=-1))


f = vp.ScalingProjector(mra, prec)(lambda r: float(gauss(r)))


@pytest.fixture(autouse=True)
def no_tqdm(monkeypatch):
    """Makes ``import tqdm`` fail, so that no bar is in the output of the tests."""
    monkeypatch.setitem(sys.modules, "tqdm", None)


def read_cube(path):
    """Comment, atoms, steps, grid points and values, read line by line."""
    lines = path.read_text().splitlines()
    head = [line.split() for line in lines[2:6]]
    natoms, origin = int(head[0][0]), np.array(head[0][1:], dtype=float)
    npts = [int(x[0]) for x in head[1:]]
    steps = np.array([x[1:] for x in head[1:]], dtype=float)
    atoms = [line.split() for line in lines[6 : 6 + natoms]]
    assert all(int(a[0]) == float(a[1]) for a in atoms)
    atoms = [(int(a[0]), tuple(float(x) for x in a[2:])) for a in atoms]

    nz = npts[2]
    per_row = [6] * (nz // 6) + [nz % 6] * (nz % 6 > 0)
    values = [line.split() for line in lines[6 + natoms :]]
    assert [len(x) for x in values] == per_row * (npts[0] * npts[1])
    values = [x for line in values for x in line]
    assert all(re.fullmatch(r"-?\d\.\d{5}E[+-]\d\d", x) for x in values)

    index = np.stack(np.indices(npts), axis=-1)
    values = np.array(values, dtype=float).reshape(npts)
    return lines[0], atoms, steps, origin + index @ steps, values


def test_explicit_grid(tmp_path):
    path = tmp_path / "f.cube"
    before = f.nNodes(), f.squaredNorm()
    assert vampyr.write_cube(path, f, atoms=water, comment="Test", **skewed) == path
    assert (f.nNodes(), f.squaredNorm()) == before
    comment, atoms, steps, points, values = read_cube(path)
    assert comment == "Test"
    assert atoms == water
    assert steps * [[6], [8], [10]] == pytest.approx(np.array(skewed["vectors"]))
    assert points[0, 0, 0] == pytest.approx(np.array(skewed["origin"]))
    assert values.shape == (7, 9, 11)
    assert values == pytest.approx(gauss(points), abs=2e-5)


def test_whole_world(tmp_path):
    """No false zeros on the faces."""
    wide = vp.GaussFunc(beta=0.002, alpha=1.0, position=center)
    tree = vp.ScalingProjector(mra, prec)(wide)
    grid = dict(origin=[-20] * 3, vectors=40 * np.eye(3), npts=[6, 7, 12])
    path = vampyr.write_cube(str(tmp_path / "world.cube"), tree, **grid)
    _, atoms, _, points, values = read_cube(path)
    assert atoms == []
    exact = np.exp(-0.002 * np.sum((points - center) ** 2, axis=-1))
    assert values == pytest.approx(exact, abs=2e-5)


@pytest.mark.parametrize(
    "name, names",
    [("phi.cube", ["phi_re.cube", "phi_im.cube"]), ("phi", ["phi_re", "phi_im"])],
)
def test_complex_tree(tmp_path, name, names):
    paths = vampyr.write_cube(tmp_path / name, f * (0.5 - 2.0j), **skewed)
    assert [p.name for p in paths] == names
    assert sorted(os.listdir(tmp_path)) == sorted(names)
    for path, factor in zip(paths, (0.5, -2.0)):
        _, _, _, points, values = read_cube(path)
        assert values == pytest.approx(factor * gauss(points), abs=4e-5)


def test_blocks(tmp_path, monkeypatch):
    whole = vampyr.write_cube(tmp_path / "whole.cube", f, **skewed).read_bytes()
    for block in (1, 2 * 9 * 11 + 5):
        monkeypatch.setattr(vampyr.cube, "_BLOCK_POINTS", block)
        path = vampyr.write_cube(tmp_path / "blocks.cube", f, **skewed)
        assert path.read_bytes() == whole


def test_automatic_grid(tmp_path):
    path = vampyr.write_cube(tmp_path / "auto.cube", f, atoms=water, spacing=0.3)
    _, _, steps, points, values = read_cube(path)
    positions = np.array([position for _, position in water])
    lower, upper = points[0, 0, 0], points[-1, -1, -1]
    assert steps == pytest.approx(0.3 * np.eye(3))
    assert np.all(positions.min(axis=0) - lower >= 5.0 - 1e-9)
    assert np.all(upper - positions.max(axis=0) >= 5.0 - 1e-9)
    assert np.all(upper - lower < np.ptp(positions, axis=0) + 10.0 + 0.3)
    middle = 0.5 * (positions.min(axis=0) + positions.max(axis=0))
    assert 0.5 * (lower + upper) == pytest.approx(middle, abs=1e-9)
    assert values.sum() * 0.3**3 == pytest.approx(f.integrate(), rel=1e-3)


@pytest.mark.parametrize("x", [0.1, 11.638, 11.6381, -7.77])
def test_automatic_grid_of_one_atom(tmp_path, x):
    """The same number of points at every position, round-off or not."""
    atoms = [(1, (x, 0.0, 0.0))]
    path = vampyr.write_cube(
        tmp_path / "atom.cube", f, atoms=atoms, margin=5, spacing=1
    )
    _, _, _, points, values = read_cube(path)
    assert values.shape == (11, 11, 11)
    assert points[5, 5, 5] == pytest.approx(np.array(atoms[0][1]), abs=1e-9)


def test_automatic_grid_of_complex_tree(tmp_path):
    grid = dict(atoms=water, margin=1.5, spacing=0.5)
    paths = vampyr.write_cube(tmp_path / "phi.cube", f * (1.0 + 2.0j), **grid)
    real, imag = (read_cube(path) for path in paths)
    assert real[1] == imag[1] == water
    assert real[4] == pytest.approx(gauss(real[3]), abs=2e-5)
    assert imag[4] == pytest.approx(2.0 * gauss(imag[3]), abs=4e-5)


def test_extreme_values(tmp_path, monkeypatch):
    """Exponents of three digits would join two numbers."""
    fake = np.array([-1e-120, 1e-99, -1e99, 0, 1, -1, 2, 3, 4, 5, 6, 7])
    blocks = iter(fake.reshape(3, 4))
    monkeypatch.setattr(vampyr.cube, "_BLOCK_POINTS", 1)
    monkeypatch.setattr(vp, "evaluate", lambda func, points: next(blocks))
    _, _, _, _, values = read_cube(
        vampyr.write_cube(tmp_path / "extreme.cube", f, **small)
    )
    fake[0] = 0.0
    assert values.ravel() == pytest.approx(fake)


@pytest.mark.parametrize("bad", [np.nan, np.inf, -1e100, -9.9999999e99])
@pytest.mark.parametrize("factor", [1.0, 1.0j])
def test_no_partial_file(tmp_path, monkeypatch, bad, factor):
    """An error in the second block: old files unchanged, nothing left behind."""
    tree = f if factor == 1.0 else f * factor
    vampyr.write_cube(tmp_path / "f.cube", tree, **small)
    old = {p: p.read_bytes() for p in tmp_path.iterdir()}
    blocks = iter([np.ones(4), np.full(4, bad)])
    monkeypatch.setattr(vampyr.cube, "_BLOCK_POINTS", 1)
    monkeypatch.setattr(vp, "evaluate", lambda func, points: next(blocks))
    with pytest.raises(ValueError, match="finite"):
        vampyr.write_cube(tmp_path / "f.cube", tree, **small)
    assert {p: p.read_bytes() for p in tmp_path.iterdir()} == old


def test_write_error(tmp_path):
    """A full disk: writing and then closing the file fails."""
    resource = pytest.importorskip("resource")
    grid = dict(origin=[-1] * 3, vectors=2 * np.eye(3), npts=[9, 9, 17])
    limits = resource.getrlimit(resource.RLIMIT_FSIZE)
    for size in range(1000, 18000, 1700):
        try:
            resource.setrlimit(resource.RLIMIT_FSIZE, (size, limits[1]))
            with pytest.raises(OSError):
                vampyr.write_cube(tmp_path / "f.cube", f * 1.0j, **grid)
        finally:
            resource.setrlimit(resource.RLIMIT_FSIZE, limits)
        assert os.listdir(tmp_path) == []


def test_progress_bar(tmp_path, monkeypatch):
    """A stand-in for tqdm sees each plane once; the file is the same."""
    plain = vampyr.write_cube(tmp_path / "plain.cube", f, **skewed).read_bytes()
    seen = []

    def tqdm(iterable, total, **kwargs):
        for item in iterable:
            seen.append(total)
            yield item

    monkeypatch.setitem(sys.modules, "tqdm", types.SimpleNamespace(tqdm=tqdm))
    path = vampyr.write_cube(tmp_path / "bar.cube", f, **skewed)
    assert seen == [7] * 7
    assert path.read_bytes() == plain


@pytest.mark.parametrize(
    "change",
    [
        {"npts": [3, 1, 3]},
        {"npts": [3, 3]},
        {"origin": [0, np.nan, 0]},
        {"origin": None},
        {"vectors": [1, 1, 1]},
        {"atoms": [(1, (0, 0))]},
        {"comment": "two\nlines"},
        {"margin": 1.0},
        {"spacing": 1.0},
        {"origin": None, "vectors": None, "npts": None},
        {"origin": None, "vectors": None, "npts": None, "atoms": water, "margin": 0},
        {"origin": None, "vectors": None, "npts": None, "atoms": water, "spacing": -1},
    ],
)
def test_wrong_arguments(tmp_path, change):
    with pytest.raises(ValueError, match="write_cube"):
        vampyr.write_cube(tmp_path / "f.cube", f, **{**small, **change})
    assert os.listdir(tmp_path) == []
