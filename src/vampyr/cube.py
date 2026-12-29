"""Gaussian cube files of three-dimensional function trees."""

import contextlib
import operator
import tempfile
from pathlib import Path

import numpy as np

from ._vampyr import vampyr3d

__all__ = ["write_cube"]

# Grid points evaluated at a time; limits the memory
_BLOCK_POINTS = 5_000_000


def _array(name, value, shape):
    """value as an array of finite floats with the given shape."""
    array = np.array(value, dtype=float)
    if array.shape != shape or not np.all(np.isfinite(array)):
        raise ValueError(f"write_cube: {name} must be finite numbers of shape {shape}")
    return array


def _automatic_grid(atoms, margin, spacing):
    """Origin, edges and npts of a box around the atoms, centred on them."""
    if not atoms:
        raise ValueError("write_cube: give atoms, or origin, vectors and npts")
    margin = 5.0 if margin is None else margin
    spacing = 0.2 if spacing is None else spacing
    if not (0 < margin < np.inf and 0 < spacing < np.inf):
        raise ValueError("write_cube: margin and spacing must be positive")
    positions = np.array([position for _, position in atoms])
    lower, upper = positions.min(axis=0) - margin, positions.max(axis=0) + margin
    # Rounded first: 50.00000000000001 steps are 50, not 51
    nsteps = np.ceil(np.round((upper - lower) / spacing, 9)).astype(int)
    edges = nsteps * spacing
    return 0.5 * (lower + upper - edges), np.diag(edges), nsteps + 1


def _progress(planes, nplanes):
    """planes with a progress bar if tqdm is installed."""
    try:
        from tqdm import tqdm
    except ImportError:
        return planes
    return tqdm(planes, total=nplanes, desc="write_cube", unit="plane")


def _header(origin, steps, npts, atoms, comment):
    """Comments, number of atoms and origin, three axes, atoms."""
    if "\n" in comment or "\r" in comment:
        raise ValueError("write_cube: comment must not contain a line break")

    def line(integer, *reals):
        return " ".join([f"{integer:5d}"] + [f"{x:16.10f}" for x in reals]) + "\n"

    lines = [
        f"{comment or 'Written by VAMPyR'}\n",
        "OUTER LOOP: X, MIDDLE LOOP: Y, INNER LOOP: Z\n",
        line(len(atoms), *origin),
        *(line(n, *step) for n, step in zip(npts, steps)),
    ]
    for charge, position in atoms:
        lines.append(line(charge, float(charge), *position))
    return "".join(lines)


def _write_values(file, values, nz):
    """Values with z fastest, 6 per line, and a new line after each z row."""
    # Rounded to six digits, larger values are 1e100
    if not np.all(np.abs(values) < 9.999995e99):
        raise ValueError("write_cube: function values must be finite and below 1e100")
    # An exponent of three digits would join two numbers
    values = np.where(np.abs(values) < 1e-99, 0.0, values)
    row = ("%13.5E" * 6 + "\n") * (nz // 6)
    if nz % 6:
        row += "%13.5E" * (nz % 6) + "\n"
    file.write(row * (values.size // nz) % tuple(values))


def _evaluate_planes(func, origin, steps, npts):
    """One plane of values after the other, evaluated in blocks of planes."""
    nx, ny, nz = npts
    j, k = np.indices((ny, nz)).reshape(2, -1, 1)
    plane = j * steps[1] + k * steps[2]
    nblock = max(1, _BLOCK_POINTS // (ny * nz))
    for start in range(0, nx, nblock):
        i = np.arange(start, min(start + nblock, nx)).reshape(-1, 1, 1)
        points = origin + i * steps[0] + plane
        yield from vampyr3d.evaluate(func, points.reshape(-1, 3)).reshape(-1, ny * nz)


def write_cube(
    filename,
    func,
    origin=None,
    vectors=None,
    npts=None,
    atoms=(),
    margin=None,
    spacing=None,
    comment="",
):
    """Write a three-dimensional function tree to a Gaussian cube file.

    All lengths are in bohr. The grid is either a box around the atoms ::

        water = [(8, (0, 0, 0.22)), (1, (0, 1.43, -0.89)), (1, (0, -1.43, -0.89))]
        vampyr.write_cube("rho.cube", rho, atoms=water)

    or it is given by ``origin``, ``vectors`` and ``npts``, all three together. It then
    starts at ``origin`` and has ``npts[i]`` points along the edge ``vectors[i]``, both
    ends included ::

        vampyr.write_cube(
            "rho.cube",
            rho,
            origin=[-5, -5, -5],
            vectors=[[10, 0, 0], [0, 10, 0], [0, 0, 10]],
            npts=[80, 80, 80],
        )

    Points outside the world get the value zero. The tree is not changed. If tqdm is
    installed, a progress bar is shown.

    The grid is evaluated in blocks of whole planes along the last two edges, so the
    memory does not grow with ``npts[0]``. A copy of the tree is made for each block (see
    ``vampyr3d.evaluate``), so do not change the tree in another thread meanwhile.

    The file appears under its name only when it is complete.

    MRChem can read the file as an initial guess if ``atoms`` are given and the name has
    the form that it expects, for instance ``phi_p_scf_idx_0_re.cube``. Its input must
    then use ``world_unit = bohr``. It counts every file as one orbital, the ``_im``
    files as well.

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
    margin : float
        Automatic grid: smallest distance from an atom to a face, 5.0 by default.
    spacing : float
        Automatic grid: distance between two points, 0.2 by default. It is kept exactly;
        the box is made larger to fit.
    comment : str
        First line of the file.

    Returns
    -------
    pathlib.Path or tuple of two pathlib.Path
        The written file, or the files of the real and the imaginary part.
    """
    path = Path(filename)
    atoms = [
        (operator.index(charge), _array("atom positions", position, (3,)))
        for charge, position in atoms
    ]
    if origin is None and vectors is None and npts is None:
        origin, vectors, npts = _automatic_grid(atoms, margin, spacing)
    elif origin is None or vectors is None or npts is None:
        raise ValueError("write_cube: give all of origin, vectors and npts, or none")
    elif margin is not None or spacing is not None:
        raise ValueError("write_cube: margin and spacing are for the automatic grid")
    origin = _array("origin", origin, (3,))
    vectors = _array("vectors", vectors, (3, 3))
    if abs(np.linalg.det(vectors)) <= 1e-10 * np.linalg.norm(vectors, axis=1).prod():
        raise ValueError("write_cube: vectors must not be zero or lie in one plane")
    npts = [operator.index(n) for n in npts]
    if len(npts) != 3 or min(npts) < 2:
        raise ValueError("write_cube: npts must be three numbers of at least 2")
    steps = vectors / (np.array(npts)[:, None] - 1)
    header = _header(origin, steps, npts, atoms, comment)

    paths = [path]
    if isinstance(func, vampyr3d.ComplexFunctionTree):
        paths = [path.with_name(f"{path.stem}_{p}{path.suffix}") for p in ("re", "im")]

    # In the target folder, so that the complete files only need to be renamed
    with tempfile.TemporaryDirectory(dir=path.parent, prefix=".write_cube-") as folder:
        partial = [Path(folder, p.name) for p in paths]
        with contextlib.ExitStack() as stack:
            files = [
                stack.enter_context(open(p, "w", encoding="utf-8")) for p in partial
            ]
            for file in files:
                file.write(header)
            planes = _evaluate_planes(func, origin, steps, npts)
            for plane in _progress(planes, npts[0]):
                for file, part in zip(files, (np.real, np.imag)):
                    _write_values(file, part(plane), npts[2])
        for p, target in zip(partial, paths):
            p.replace(target)
    return tuple(paths) if len(paths) > 1 else path
