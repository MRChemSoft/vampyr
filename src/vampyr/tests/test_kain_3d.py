import numpy as np

from vampyr import KAIN
from vampyr import vampyr3d as vp

order = 5
prec = 1.0e-4

mra = vp.MultiResolutionAnalysis(box=[-4, 4], order=order)
P = vp.ScalingProjector(mra, prec=prec)
Pc = vp.ComplexScalingProjector(mra, prec=prec)

coupling = 0.05


def r2(r):
    return r[0] ** 2 + r[1] ** 2 + r[2] ** 2


def g_fn(r):
    return 0.8 * np.exp(-r2(r))


def b1_fn(r):
    return np.exp(-0.5 * r2(r))


def b2_fn(r):
    return r[0] * np.exp(-r2(r))


g = P(g_fn)
b1, b2 = P(b1_fn), P(b2_fn)


def G(X):
    """Two functions coupled pointwise: X = [[g, c], [c, g]] X + b."""
    return np.array(
        [
            (g * X[0]).crop(prec) + X[1] * coupling + b1,
            (g * X[1]).crop(prec) + X[0] * coupling + b2,
        ]
    )


def exact(r):
    a, det = 1.0 - g_fn(r), (1.0 - g_fn(r)) ** 2 - coupling**2
    return (a * b1_fn(r) + coupling * b2_fn(r)) / det, (
        coupling * b1_fn(r) + a * b2_fn(r)
    ) / det


def solve(kain, max_iter=100):
    X = np.array([P(lambda r: 0.0), P(lambda r: 0.0)])
    for iteration in range(max_iter):
        F = G(X) - X
        if max(f.norm() for f in F) < prec:
            return X, iteration
        step = kain.accelerate(X, F)
        assert isinstance(step, np.ndarray) and step.dtype == object
        X = X + step
    return X, max_iter


def test_coupled_functions():
    X, n_kain = solve(KAIN(history=5))
    exact_1, exact_2 = P(lambda r: exact(r)[0]), P(lambda r: exact(r)[1])
    assert (X[0] - exact_1).norm() < 1.0e-3 * exact_1.norm()
    assert (X[1] - exact_2).norm() < 1.0e-3 * exact_2.norm()
    assert n_kain < 20  # the plain iteration needs 38


def test_complex_3d():
    bc = Pc(lambda r: complex(b1_fn(r), b2_fn(r)))
    kain = KAIN(history=4)
    z = Pc(lambda r: 0j)
    for _ in range(60):
        f = (g * z).crop(prec) + bc - z
        if f.norm() < prec:
            break
        step = kain.accelerate(z, f)
        step.crop(prec)
        z = z + step
    exact_c = Pc(lambda r: complex(b1_fn(r), b2_fn(r)) / (1.0 - g_fn(r)))
    assert isinstance(z, vp.ComplexFunctionTree)
    assert (z - exact_c).norm() < 1.0e-3 * exact_c.norm()
