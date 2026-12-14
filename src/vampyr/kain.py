"""Krylov-accelerated inexact Newton (KAIN) for fixed-point iterations on trees."""

from functools import reduce

import numpy as np

from ._vampyr import vampyr1d, vampyr2d, vampyr3d

__all__ = ["KAIN"]

_MODULES = {}


def _module(tree):
    """The vampyr1d/2d/3d module a tree belongs to, or None for other objects."""
    kind = type(tree)
    if kind not in _MODULES:
        _MODULES[kind] = next(
            (
                m
                for m in (vampyr1d, vampyr2d, vampyr3d)
                if isinstance(tree, (m.FunctionTree, m.ComplexFunctionTree))
            ),
            None,
        )
    return _MODULES[kind]


def _inner(a, b):
    """<a|b>, antilinear in a: vampyr ``dot`` for trees, ``numpy.vdot`` for arrays."""
    if isinstance(a, np.ndarray):
        return np.vdot(a, b)
    module = _module(a)
    if module is None:
        raise TypeError(f"KAIN has no inner product for {type(a).__name__}")
    return module.dot(a, b)


def _scalar(c):
    """Python float when the value is real, so that real trees stay real."""
    c = complex(c)
    return c.real if c.imag == 0.0 else c


def _combine(terms):
    """sum_k c_k g_k from (c_k, g_k) pairs, in one pass for trees of one type."""
    terms = [(_scalar(c), g) for c, g in terms]
    module = _module(terms[0][1])
    if module is not None and len({type(g) for _, g in terms}) == 1:
        try:
            return module.sum(terms)
        except TypeError:  # complex coefficients on real trees
            pass
    # numpy arrays, or real and complex trees mixed (a real guess, complex updates)
    return reduce(
        lambda total, t: total + t[1] * t[0], terms[1:], terms[0][1] * terms[0][0]
    )


def _copy_function(f):
    """Independent copy: ``deepCopy()`` or ``copy()`` if f has one, else ``f * 1.0``."""
    if hasattr(f, "deepCopy"):
        return f.deepCopy()
    if hasattr(f, "copy"):
        return f.copy()
    return f * 1.0


def _is_sequence(x):
    return isinstance(x, (list, tuple)) or (
        isinstance(x, np.ndarray) and x.dtype == object
    )


class KAIN:
    """Krylov-accelerated inexact Newton (KAIN) for fixed-point iterations.

    KAIN (R. J. Harrison, J. Comput. Chem. 25, 328 (2004)) accelerates an iteration
    ``x <- x + f(x)``, where ``f`` is the update from one step of a fixed-point map,
    for instance one Helmholtz step of an SCF or a linear-response equation. It uses
    the iterates ``x_i`` and updates ``f_i`` of the last ``history`` iterations (``m``
    is the newest), finds the coefficients ``c_j`` from the Galerkin condition ::

        < x_i - x_m | f_m + sum_j c_j (f_j - f_m) > = 0,    i, j = 0 .. m-1

    and returns the step ::

        f_m + sum_j c_j [(x_j - x_m) + (f_j - f_m)]

    The term ``sum_j c_j (x_j - x_m)`` is a Newton step within the span of the
    differences ``x_i - x_m``, with the Jacobian estimated from the differences of the
    updates; the remaining terms are the update predicted after that step, which the
    Galerkin condition makes orthogonal to the span. The algorithm and the meaning of
    ``history`` are those of MRChem's ``KAIN`` class (``history=5`` is MRChem's
    ``kain = 5``), except that the coefficients are real by default.

    KAIN pays off when each iteration is expensive and convergence is held back by a
    few slow modes, as in SCF and response calculations or a self-consistent reaction
    field. A call computes at most ``2 * history - 1`` new inner products and one sum
    of trees per function, and between calls ``history - 1`` iterations are kept, that
    is ``2 * (history - 1)`` copies of the functions.

    Works with ``FunctionTree`` and ``ComplexFunctionTree`` in any dimension, and with
    anything else that supports ``+``, multiplication by a scalar and an inner product
    (see ``inner``), e.g. numpy arrays.

    Parameters
    ----------
    history : int
        Number of iterations used, including the newest. The Krylov subspace has
        ``history - 1`` directions; ``history=1`` gives the plain iteration.
    complex_coefficients : bool
        Solve the Galerkin condition over the complex numbers, as MRChem does. By
        default the real part of the inner products is used, which treats complex
        functions as a real vector space. That is the consistent choice when the map
        depends on the complex conjugate of the functions, as SCF and response maps
        with complex orbitals do through the density and exchange; complex
        coefficients assume a holomorphic map. Makes no difference for real functions.
    separate : bool
        Solve one Galerkin system per function instead of one shared by all of them
        (MRChem's ``sepOrbitals``). Shared coefficients account for the coupling
        between the functions through the potential and the orthonormalization.
        Separate ones suit independent functions; with the orbitals of a molecule the
        iteration can oscillate where shared coefficients converge.
    copy : bool
        Store copies, made with ``deepCopy()`` or ``copy()`` where the object has one
        and as ``f * 1.0`` otherwise, so that later in-place changes by the caller
        (``normalize``, ``crop``, ...) do not alter the history. ``False`` saves time
        and transient memory when the caller never modifies the functions it passed in.
    prec : float, optional
        Crop every combined step to this precision.
    inner : callable, optional
        Inner product ``inner(a, b) = <a|b>``, antilinear in ``a``. Defaults to
        ``dot`` of the matching ``vampyr1d``/``vampyr2d``/``vampyr3d`` module, or
        ``numpy.vdot``; required for other types.
    rcond : float, optional
        Cutoff for small singular values of the Galerkin system, which is solved with
        ``numpy.linalg.lstsq``; a degenerate history gives the minimum-norm
        coefficients rather than an error.

    Examples
    --------
    An SCF loop::

        kain = vampyr.KAIN(history=5)
        for iteration in range(max_iter):
            Phi_np1 = ...   # one fixed-point step from Phi, orthonormalized
            dPhi = [p_np1 - p for p_np1, p in zip(Phi_np1, Phi)]
            if max(d.norm() for d in dPhi) < threshold:
                break
            step = kain.accelerate(Phi, dPhi)
            Phi = orthonormalize([p + s for p, s in zip(Phi, step)])

    Call :meth:`clear` when the problem changes, e.g. between field strengths in a
    scan, and :meth:`clear` or :meth:`rotate` when the functions are rotated among
    themselves.
    """

    def __init__(
        self,
        history=5,
        complex_coefficients=False,
        separate=False,
        copy=True,
        prec=None,
        inner=None,
        rcond=None,
    ):
        if int(history) < 1:
            raise ValueError("history must be at least 1")
        self.history = int(history)
        self.complex_coefficients = bool(complex_coefficients)
        self.separate = bool(separate)
        self.copy = bool(copy)
        self.prec = prec
        self.inner = _inner if inner is None else inner
        self.rcond = rcond
        self._x = []
        self._f = []
        self._ids = []
        self._count = 0
        self._dots = {}

    def __len__(self):
        """Number of iterations kept, at most ``history - 1`` between calls."""
        return len(self._x)

    def __repr__(self):
        return f"KAIN(history={self.history}, stored={len(self)})"

    def clear(self):
        """Forget the history; the next :meth:`accelerate` returns the plain update."""
        self._x.clear()
        self._f.clear()
        self._ids.clear()
        self._dots.clear()

    def rotate(self, U):
        """Rotate the stored history along with the functions.

        Call this after transforming the functions as ``Phi -> U @ Phi``, that is
        ``Phi_i' = sum_j U_ij Phi_j`` (for instance a diagonalization of the Fock
        matrix in a solver that works in canonical orbitals), so that differences
        between stored iterates stay meaningful. For unitary ``U`` the
        shared-coefficient step then rotates with the functions. :meth:`clear` is the
        alternative, and what MRChem does.

        Parameters
        ----------
        U : array_like
            Square matrix with one row and one column per function.
        """
        U = np.asarray(U)
        if self._x and U.shape != (len(self._x[-1]), len(self._x[-1])):
            raise ValueError(
                f"U has shape {U.shape}, expected {(len(self._x[-1]),) * 2}"
            )
        for stored in (self._x, self._f):
            for k, functions in enumerate(stored):
                stored[k] = [_combine(list(zip(row, functions))) for row in U]
        self._dots.clear()

    def accelerate(self, x, f):
        """Store an iteration and return the KAIN step.

        Parameters
        ----------
        x : tree or sequence of trees
            Current iterate, with all functions of the problem (e.g. all orbitals).
        f : tree or sequence of trees
            Plain update for ``x``: the fixed-point map applied to ``x``, minus ``x``.

        Returns
        -------
        tree or sequence of trees
            The step, in the same form as ``x`` (a list for lists and tuples, an
            object array for numpy arrays). The next iterate is ``x + step``. On the
            first call, and always with ``history=1``, the step is ``f`` itself.
        """
        sequence = _is_sequence(x)
        xs, fs = (list(x), list(f)) if sequence else ([x], [f])
        if len(xs) != len(fs):
            raise ValueError(f"got {len(xs)} functions but {len(fs)} updates")
        if self._x and len(self._x[-1]) != len(xs):
            raise ValueError("the number of functions changed; call clear() first")

        steps = fs
        if self.history > 1:
            self._store(xs, fs)
            m = len(self._x) - 1
            if m > 0:
                coefficients = self._coefficients(m)
                steps = [self._expand(n, m, coefficients[n]) for n in range(len(xs))]
                if self.prec is not None:
                    for step in steps:
                        step.crop(self.prec)
            if len(self._x) == self.history:
                self._drop_oldest()  # used for the last time

        if not sequence:
            return steps[0]
        if isinstance(x, np.ndarray):
            out = np.empty(len(steps), dtype=object)
            for n, step in enumerate(steps):
                out[n] = step
            return out
        return list(steps)

    def _store(self, xs, fs):
        if self.copy:
            xs = [_copy_function(g) for g in xs]
            fs = [_copy_function(g) for g in fs]
        self._x.append(xs)
        self._f.append(fs)
        self._ids.append(self._count)
        self._count += 1
        while len(self._x) > self.history:  # history lowered by the caller
            self._drop_oldest()

    def _drop_oldest(self):
        oldest = self._ids.pop(0)
        del self._x[0]
        del self._f[0]
        self._dots = {k: v for k, v in self._dots.items() if oldest not in k[1:]}

    def _dot(self, n, a, b):
        """Cached <x_a | f_b> of function n, with a and b positions in the history."""
        key = (n, self._ids[a], self._ids[b])
        if key not in self._dots:
            self._dots[key] = self.inner(self._x[a][n], self._f[b][n])
        return self._dots[key]

    def _coefficients(self, m):
        """Solve the Galerkin condition: one coefficient vector per function."""
        systems = []
        for n in range(len(self._x[m])):
            G = np.array(
                [[self._dot(n, a, b) for b in range(m + 1)] for a in range(m + 1)]
            )
            # <x_i - x_m | f_j - f_m> and <x_i - x_m | f_m>, from <x_a | f_b>
            A = G[:m, :m] - G[:m, m][:, None] - G[m, :m][None, :] + G[m, m]
            b = G[:m, m] - G[m, m]
            if not self.complex_coefficients:
                A, b = A.real, b.real
            systems.append((A, b))
        if self.separate:
            return [self._solve(A, b) for A, b in systems]
        c = self._solve(sum(A for A, _ in systems), sum(b for _, b in systems))
        return [c] * len(systems)

    def _solve(self, A, b):
        return np.linalg.lstsq(A, -b, rcond=self.rcond)[0]

    def _expand(self, n, m, c):
        """f_m + sum_j c_j [(x_j - x_m) + (f_j - f_m)] for function n, as one sum."""
        s = np.sum(c)
        terms = [(1.0 - s, self._f[m][n]), (-s, self._x[m][n])]
        for j in range(m):
            terms += [(c[j], self._x[j][n]), (c[j], self._f[j][n])]
        return _combine(terms)
