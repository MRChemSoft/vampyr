"""Gaussian cube files of three-dimensional function trees."""

import operator
import os
from pathlib import Path

import numpy as np

from ._vampyr import vampyr3d

__all__ = ["write_cube"]

# Grid points evaluated at a time; limits the memory
_BLOCK_POINTS = 5_000_000


def _array(name, value, shape):
    """value as an array of finite floats with the given shape."""
    array = np.asarray(value, dtype=float)
    if array.shape != shape or not np.all(np.isfinite(array)):
        raise ValueError(f"write_cube: {name} must be finite numbers of shape {shape}")
    return array


def _header(origin, steps, npts, atoms, comment):
    """Comments, number of atoms and origin, three axes, atoms."""
    if comment.splitlines() not in ([], [comment]):
        raise ValueError("write_cube: comment must not contain a line break")

    def line(integer, *reals):
        return " ".join([f"{integer:5d}"] + [f"{x:16.10f}" for x in reals]) + "\n"

    lines = [f"{comment or 'Written by VAMPyR'}\n"]
    lines += ["OUTER LOOP: X, MIDDLE LOOP: Y, INNER LOOP: Z\n"]
    lines += [line(len(atoms), *origin)]
    lines += [line(n, *step) for n, step in zip(npts, steps)]
    for charge, position in atoms:
        position = _array("atom positions", position, (3,))
        lines += [line(operator.index(charge), float(charge), *position)]
    return "".join(lines)


def _write_values(file, values, nz):
    """Values with z fastest, 6 per line, and a new line after each z row."""
    if not np.all(np.abs(values) < 1e100):
        raise ValueError("write_cube: function values must be finite and below 1e100")
    # An exponent of three digits would join two numbers
    values = np.where(np.abs(values) < 1e-99, 0.0, values)
    row = ("%13.5E" * 6 + "\n") * (nz // 6)
    if nz % 6:
        row += "%13.5E" * (nz % 6) + "\n"
    file.write(row * (values.size // nz) % tuple(values))


def write_cube(filename, func, origin, vectors, npts, atoms=(), comment=""):
    """Write a three-dimensional function tree to a Gaussian cube file.

    All lengths are in bohr. The grid has ``npts[i]`` points along the edge
    ``vectors[i]``, both ends included, and starts at ``origin``. Points outside the
    world get the value zero. The tree is not changed. ::

        vampyr.write_cube(
            "rho.cube",
            rho,
            origin=[-5, -5, -5],
            vectors=[[10, 0, 0], [0, 10, 0], [0, 0, 10]],
            npts=[80, 80, 80],
            atoms=[(8, (0.0, 0.0, 0.0))],
        )

    The grid is evaluated in blocks, so the memory does not depend on the number of
    points. A copy of the tree is made for each block (see ``vampyr3d.evaluate``).

    The file appears under its name only when it is complete.

    Parameters
    ----------
    filename : path-like
        File to write; an existing file is replaced. A complex function gives two
        files with the real and the imaginary part: ``phi_re.cube`` and
        ``phi_im.cube`` for ``phi.cube``.
    func : vampyr3d.FunctionTree or vampyr3d.ComplexFunctionTree
        Function to write, in a world that is not periodic.
    origin : array_like, shape (3,)
        First grid point.
    vectors : array_like, shape (3, 3)
        The three edges of the grid, one per row.
    npts : sequence of 3 int
        Number of points along each edge, at least 2.
    atoms : sequence of (int, (float, float, float))
        Atomic number and position of each atom.
    comment : str
        First line of the file.

    Returns
    -------
    pathlib.Path or tuple of two pathlib.Path
        The written file, or the files of the real and the imaginary part.
    """
    path = Path(filename)
    origin = _array("origin", origin, (3,))
    vectors = _array("vectors", vectors, (3, 3))
    npts = [operator.index(n) for n in npts]
    if len(npts) != 3 or min(npts) < 2:
        raise ValueError("write_cube: npts must be three numbers of at least 2")
    nx, ny, nz = npts
    steps = vectors / (np.array(npts)[:, None] - 1)
    header = _header(origin, steps, npts, atoms, comment)

    if isinstance(func, vampyr3d.ComplexFunctionTree):
        paths = [path.with_name(f"{path.stem}_{p}{path.suffix}") for p in ("re", "im")]
        parts = [np.real, np.imag]
    else:
        paths, parts = [path], [np.asarray]

    j, k = np.meshgrid(np.arange(ny), np.arange(nz), indexing="ij")
    plane = j.reshape(-1, 1) * steps[1] + k.reshape(-1, 1) * steps[2]
    nblock = max(1, _BLOCK_POINTS // (ny * nz))

    partial = [p.with_name(f"{p.name}.{os.getpid()}.tmp") for p in paths]
    files = []
    try:
        for p in partial:
            files.append(open(p, "w", encoding="utf-8"))
            files[-1].write(header)
        for start in range(0, nx, nblock):
            i = np.arange(start, min(start + nblock, nx)).reshape(-1, 1, 1)
            points = origin + i * steps[0] + plane
            values = vampyr3d.evaluate(func, points.reshape(-1, 3))
            for slab in values.reshape(-1, ny * nz):
                for file, part in zip(files, parts):
                    _write_values(file, part(slab), nz)
        for file in files:
            file.close()
        for p, target in zip(partial, paths):
            os.replace(p, target)
    finally:
        for file in files:
            file.close()
        for p in partial[: len(files)]:
            if p.exists():
                p.unlink()
    return tuple(paths) if len(paths) > 1 else path
