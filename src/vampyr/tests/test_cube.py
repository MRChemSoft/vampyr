import os
import re
import sys
import types

import numpy as np
import pytest

import vampyr
from vampyr import vampyr3d as vp

prec = 1.0e-6
center = np.array([0.3, -0.2, 0.1])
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
    return np.exp(-0.7 * np.sum((r - center) ** 2, axis=-1))


f = vp.ScalingProjector(mra, prec)(vp.GaussFunc(beta=0.7, position=center))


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


def test_default_grid_of_one_atom(tmp_path):
    """Round-off, here 50.00000000000001 steps, does not add a point."""
    atoms = [(1, (11.6381, 0.0, 0.0))]
    path = vampyr.write_cube(tmp_path / "atom.cube", f, atoms=atoms)
    _, _, steps, points, values = read_cube(path)
    assert values.shape == (51, 51, 51)
    assert steps == pytest.approx(0.2 * np.eye(3))
    assert points[25, 25, 25] == pytest.approx(np.array(atoms[0][1]), abs=1e-9)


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
    assert values.ravel() == pytest.approx(fake, abs=0)


@pytest.mark.parametrize("bad", [np.nan, -9.9999999e99])
def test_no_partial_file(tmp_path, monkeypatch, bad):
    """An error in the second block: old files unchanged, nothing left behind."""
    tree = f * 1.0j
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
    limits = resource.getrlimit(resource.RLIMIT_FSIZE)
    try:
        resource.setrlimit(resource.RLIMIT_FSIZE, (5000, limits[1]))
        with pytest.raises(OSError):
            vampyr.write_cube(tmp_path / "f.cube", f * 1.0j, **skewed)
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


automatic = dict(origin=None, vectors=None, npts=None)
diagonal = [(1, (0, 0, 0)), (1, (1, 1, 1))]


@pytest.mark.parametrize(
    "change, message",
    [
        ({"npts": [3, 1, 3]}, "npts must"),
        ({"npts": [3, 3]}, "npts must"),
        ({"origin": [0, np.nan, 0]}, "origin must"),
        ({"vectors": [1, 1, 1]}, "vectors must be"),
        ({"vectors": [[1, 0, 0], [0, 0, 0], [0, 0, 1]]}, "in one plane"),
        ({"vectors": [[1, 2, 3], [4, 5, 6], [7, 8, 9]]}, "in one plane"),
        ({"atoms": [(1, (0, 0))]}, "atom positions must"),
        ({"npts": None}, "give all of"),
        ({"comment": "two\nlines"}, "line break"),
        ({"margin": 1.0}, "automatic grid"),
        ({"spacing": 1.0}, "automatic grid"),
        (automatic, "give atoms"),
        ({**automatic, "atoms": diagonal, "margin": 0}, "must be positive"),
        ({**automatic, "atoms": diagonal, "spacing": -1}, "must be positive"),
    ],
)
def test_wrong_arguments(tmp_path, change, message):
    with pytest.raises(ValueError, match=message):
        vampyr.write_cube(tmp_path / "f.cube", f, **{**small, **change})
    assert os.listdir(tmp_path) == []
