"""Krylov-accelerated inexact Newton (KAIN) for fixed-point iterations on trees."""

import numpy as np

from ._vampyr import vampyr1d, vampyr2d, vampyr3d

__all__ = ["KAIN"]


def _module(tree):
    """The vampyr1d/2d/3d module a tree belongs to, or None for other objects."""
    for module in (vampyr1d, vampyr2d, vampyr3d):
        if isinstance(tree, (module.FunctionTree, module.ComplexFunctionTree)):
            return module
    return None


def _inner(a, b):
    """<a|b>, antilinear in a: vampyr ``dot`` for trees, ``numpy.vdot`` for arrays."""
    if isinstance(a, np.ndarray):
        return np.vdot(a, b)
    module = _module(a)
    if module is None:
        raise TypeError(f"KAIN has no inner product for {type(a).__name__}")
    return module.dot(a, b)


def _combine(terms):
    """sum_k c_k g_k from (c_k, g_k) pairs, in one pass for trees of one type."""
    terms = [(float(c), g) for c, g in terms]
    module = _module(terms[0][1])
    if module is not None and len({type(g) for _, g in terms}) == 1:
        return module.sum(terms)
    # numpy arrays, or a mix of real and complex trees (a real guess, complex updates)
    total = terms[0][1] * terms[0][0]
    for c, g in terms[1:]:
        total = total + g * c
    return total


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


def _as_list(x):
    return list(x) if _is_sequence(x) else [x]


def _like(x, items):
    """items in the form of x: a single item, a list, or an object array."""
    if not _is_sequence(x):
        return items[0]
    if isinstance(x, np.ndarray):
        out = np.empty(len(items), dtype=object)
        for n, item in enumerate(items):
            out[n] = item
        return out
    return items


class KAIN:
    """Krylov-accelerated inexact Newton (KAIN) for fixed-point iterations.

    KAIN (R. J. Harrison, J. Comput. Chem. 25, 328 (2004)) accelerates an iteration
    ``x <- x + f(x)``, where ``f`` is the update from one step of a fixed-point map,
    for instance one Helmholtz step of an SCF or a linear-response equation. From the
    iterates ``x_i`` and updates ``f_i`` of the last ``history`` iterations (``m`` is
    the newest) it finds the coefficients ``c_j`` from the Galerkin condition, summed
    over all functions ::

        < x_i - x_m | f_m + sum_j c_j (f_j - f_m) > = 0,    i, j = 0 .. m-1

    and returns the step ::

        f_m + sum_j c_j [(x_j - x_m) + (f_j - f_m)]

    ``history`` has the same meaning as in MRChem's KAIN (``history=5`` is
    ``kain = 5``). Unlike MRChem's, the coefficients are real, from the real part of
    the inner products: with complex functions, SCF and response maps depend on the
    complex conjugate through the density and exchange. A call computes at most
    ``2 * history - 1`` new inner products and one sum of trees per function, and
    copies of the last ``history - 1`` iterations are kept between calls.

    Works with ``FunctionTree`` and ``ComplexFunctionTree`` in any dimension, with
    numpy arrays, and with other types that support ``+`` and multiplication by a
    scalar when ``inner`` is given.

    Parameters
    ----------
    history : int
        Number of iterations used, including the newest; ``history=1`` gives the
        plain iteration.
    inner : callable, optional
        Inner product ``inner(a, b) = <a|b>``, antilinear in ``a``. Needed for types
        other than trees and numpy arrays.

    Examples
    --------
    An SCF loop::


      from vampyr import KAIN

           kain = KAIN(history=5)
           for it in range(max_iter):
           f = G(x) - x
           if f.norm() < threshold:
             break
           x = x + kain.accelerate(x, f)

      OR (in case of orbitals):

          kain = KAIN(history=5)
          for it in range(max_iter):
          dPhi = orthonormalize(G(Phi)) - Phi
          if max(d.norm() for d in dPhi) < threshold:
            break
          Phi = orthonormalize(Phi + kain.accelerate(Phi, dPhi))


    Call :meth:`clear` when the problem changes or the functions are rotated among
    themselves.
    """

    def __init__(self, history=5, inner=None):
        if int(history) < 1:
            raise ValueError("history must be at least 1")
        self.history = int(history)
        self.inner = _inner if inner is None else inner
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
        xs, fs = _as_list(x), _as_list(f)
        if len(xs) != len(fs):
            raise ValueError(f"got {len(xs)} functions but {len(fs)} updates")
        if self._x and len(self._x[-1]) != len(xs):
            raise ValueError("the number of functions changed; call clear() first")
        if self.history == 1:
            return f

        self._x.append([_copy_function(g) for g in xs])
        self._f.append([_copy_function(g) for g in fs])
        self._ids.append(self._count)
        self._count += 1
        m = len(self._x) - 1
        if m == 0:
            return f

        c = self._coefficients(m)
        steps = [self._expand(n, m, c) for n in range(len(xs))]
        while len(self._x) >= self.history:
            self._drop_oldest()  # the oldest iteration is not used again
        return _like(x, steps)

    def _drop_oldest(self):
        oldest = self._ids.pop(0)
        del self._x[0]
        del self._f[0]
        # cache keys are (function, id of x, id of f)
        self._dots = {k: v for k, v in self._dots.items() if oldest not in k[1:]}

    def _dot(self, n, i, j):
        """Cached <x_i | f_j> of function n, with i and j positions in the history."""
        key = (n, self._ids[i], self._ids[j])
        if key not in self._dots:
            self._dots[key] = self.inner(self._x[i][n], self._f[j][n])
        return self._dots[key]

    def _coefficients(self, m):
        """Solve the Galerkin condition, summed over the functions."""
        A, b = np.zeros((m, m)), np.zeros(m)
        for n in range(len(self._x[m])):
            G = np.array(
                [[self._dot(n, i, j) for j in range(m + 1)] for i in range(m + 1)]
            ).real
            # <x_i - x_m | f_j - f_m> and <x_i - x_m | f_m>, from <x_i | f_j>
            A += G[:m, :m] - G[:m, m][:, None] - G[m, :m][None, :] + G[m, m]
            b += G[:m, m] - G[m, m]
        return np.linalg.lstsq(A, -b, rcond=None)[0]

    def _expand(self, n, m, c):
        """f_m + sum_j c_j [(x_j - x_m) + (f_j - f_m)] for function n, as one sum."""
        s = np.sum(c)
        terms = [(1.0 - s, self._f[m][n]), (-s, self._x[m][n])]
        for j in range(m):
            terms += [(c[j], self._x[j][n]), (c[j], self._f[j][n])]
        return _combine(terms)
