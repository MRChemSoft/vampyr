import numpy as np
import pytest

from vampyr import KAIN
from vampyr import vampyr1d as vp

order = 5
prec = 1.0e-6

mra = vp.MultiResolutionAnalysis(box=[0, 1], order=order)
P = vp.ScalingProjector(mra, prec=prec)
Pc = vp.ComplexScalingProjector(mra, prec=prec)


def g_fn(x):
    return 0.9 * np.exp(-((x - 0.5) ** 2) / 0.05)


def h_fn(x):
    return 0.4 * np.cos(np.pi * x)


def b_fn(x):
    return np.sin(np.pi * x)


g = P(lambda r: g_fn(r[0]))
h = P(lambda r: h_fn(r[0]))
b = P(lambda r: b_fn(r[0]))

# x = g x + b: a multiplication operator with spectrum [0, 0.9], fixed point b / (1 - g)
exact = P(lambda r: b_fn(r[0]) / (1.0 - g_fn(r[0])))


def G(x):
    return (g * x).crop(prec) + b


def iterate(kain, G, x, threshold, max_iter):
    """Iterate x <- x + step(G(x) - x); return the iterate and the iterations used."""
    for iteration in range(max_iter):
        f = G(x) - x
        if f.norm() < threshold:
            return x, iteration
        x = x + kain.accelerate(x, f)
    return x, max_iter


def test_reaches_fixed_point_faster_than_plain():
    x, n_kain = iterate(KAIN(history=5), G, P(lambda r: 0.0), 1.0e-6, 100)
    assert (x - exact).norm() < 2.0e-5
    _, n_plain = iterate(KAIN(history=1), G, P(lambda r: 0.0), 1.0e-6, 100)
    assert n_kain < 40
    assert n_plain == 100


def test_first_step_is_plain_update():
    x = P(lambda r: 0.0)
    f = G(x) - x
    assert KAIN().accelerate(x, f) is f
    assert KAIN().accelerate([x], [f])[0] is f


def test_history_is_capped_and_cleared():
    kain = KAIN(history=3)
    x = P(lambda r: 0.0)
    for _ in range(6):
        f = G(x) - x
        x = x + kain.accelerate(x, f)
    # history - 1 iterations are kept between calls
    assert len(kain) == 2
    kain.clear()
    assert len(kain) == 0
    f = G(x) - x
    assert kain.accelerate(x, f) is f


def reference_steps(X, F):
    """Reference KAIN steps, built from difference trees as in MRChem."""
    m, n = len(X) - 1, len(X[-1])
    A, rhs = np.zeros((m, m)), np.zeros(m)
    for k in range(n):
        dx = [X[i][k] - X[m][k] for i in range(m)]
        df = [F[j][k] - F[m][k] for j in range(m)]
        A += np.array([[vp.dot(dx[i], df[j]).real for j in range(m)] for i in range(m)])
        rhs -= np.array([vp.dot(dx[i], F[m][k]).real for i in range(m)])
    c = np.linalg.solve(A, rhs)
    steps = []
    for k in range(n):
        step = F[m][k]
        for j in range(m):
            step = step + ((X[j][k] - X[m][k]) + (F[j][k] - F[m][k])) * float(c[j])
        steps.append(step)
    return steps


def test_complex_pair_matches_difference_form():
    b1 = Pc(lambda r: complex(b_fn(r[0]), r[0]))
    b2 = Pc(lambda r: complex(r[0] ** 2, b_fn(r[0])))

    def G2(Z):
        return [
            (g * Z[0]).crop(prec) + (h * Z[1].conj()).crop(prec) + b1,
            (g * Z[1]).crop(prec) + Z[0] * 0.1 + b2,
        ]

    kain = KAIN(history=4)
    Z = [Pc(lambda r: 0j), Pc(lambda r: 0j)]
    X, F = [], []
    for _ in range(5):
        Fz = [gz - z for gz, z in zip(G2(Z), Z)]
        X, F = (X + [Z])[-4:], (F + [Fz])[-4:]  # the last four iterations, as in kain
        step = kain.accelerate(Z, Fz)
        if len(X) > 1:
            for s, r in zip(step, reference_steps(X, F)):
                assert (s - r).norm() < 1.0e-10 * r.norm()
        Z = [z + s for z, s in zip(Z, step)]


def test_real_guess_for_complex_problem():
    bc = Pc(lambda r: complex(b_fn(r[0]), r[0]))
    iterates = []
    for x in (P(lambda r: 0.0), Pc(lambda r: 0j)):
        kain = KAIN(history=4)
        for _ in range(6):
            f = (g * x).crop(prec) + bc - x
            x = x + kain.accelerate(x, f)
        iterates.append(x)
    assert isinstance(iterates[0], vp.ComplexFunctionTree)
    assert (iterates[0] - iterates[1]).norm() < 1.0e-10 * iterates[1].norm()


class Pair:
    """Two trees with only + and * defined, like a spinor class built on trees."""

    def __init__(self, a, b):
        self.a, self.b = a, b

    def __add__(self, other):
        return Pair(self.a + other.a, self.b + other.b)

    def __mul__(self, c):
        return Pair(self.a * c, self.b * c)


def test_custom_type_matches_list_of_trees():
    """A type with its own inner product and no copy method, copied as f * 1.0."""

    def G2(u, v):
        return (g * u).crop(prec) + v * 0.05 + b, (g * v).crop(prec) + u * 0.05 + h

    on_pair = KAIN(history=4, inner=lambda p, q: vp.dot(p.a, q.a) + vp.dot(p.b, q.b))
    on_list = KAIN(history=4)
    u, v = P(lambda r: 0.0), P(lambda r: 0.0)
    for _ in range(5):
        gu, gv = G2(u, v)
        fu, fv = gu - u, gv - v
        x = Pair(u.deepCopy(), v.deepCopy())
        step = on_pair.accelerate(x, Pair(fu, fv))
        x.a.normalize()  # an in-place change after the call must not reach the history
        reference = on_list.accelerate([u, v], [fu, fv])
        assert (step.a - reference[0]).norm() < 1.0e-10 * reference[0].norm()
        assert (step.b - reference[1]).norm() < 1.0e-10 * reference[1].norm()
        u, v = u + reference[0], v + reference[1]


def test_history_is_copied():
    # aliased gets functions that the caller changes in place after each call
    kept, aliased = KAIN(history=3), KAIN(history=3)
    x = P(lambda r: 0.0)
    for _ in range(2):
        f = G(x) - x
        kept.accelerate(x.deepCopy(), f.deepCopy())
        x_alias, f_alias = x.deepCopy(), f.deepCopy()
        aliased.accelerate(x_alias, f_alias)
        x_alias.normalize()
        f_alias.normalize()
        x = x + f
    f = G(x) - x
    assert (kept.accelerate(x, f) - aliased.accelerate(x, f)).norm() < 1.0e-12


def test_complex_antilinear_map():
    """x = g x + h conj(x) + b is only real-linear; real coefficients still converge."""
    bc = Pc(lambda r: complex(b_fn(r[0]), 0.5 * b_fn(r[0]) * r[0]))
    exact_c = Pc(
        lambda r: complex(
            b_fn(r[0]) / (1.0 - g_fn(r[0]) - h_fn(r[0])),
            0.5 * b_fn(r[0]) * r[0] / (1.0 - g_fn(r[0]) + h_fn(r[0])),
        )
    )

    def Gc(z):
        return (g * z).crop(prec) + (h * z.conj()).crop(prec) + bc

    z, n_kain = iterate(KAIN(history=5), Gc, Pc(lambda r: 0j), 1.0e-6, 100)
    assert isinstance(z, vp.ComplexFunctionTree)
    assert (z - exact_c).norm() < 2.0e-5
    assert n_kain < 50


def test_bad_input():
    with pytest.raises(ValueError):
        KAIN(history=0)
    x = P(lambda r: 0.0)
    kain = KAIN()
    with pytest.raises(ValueError):
        kain.accelerate([x, x], [x])
    kain.accelerate([x], [x])
    with pytest.raises(ValueError):
        kain.accelerate([x, x], [x, x])
    kain = KAIN()
    kain.accelerate(Pair(x, x), Pair(x, x))
    with pytest.raises(TypeError):  # a custom type needs inner
        kain.accelerate(Pair(x, x), Pair(x, x))


def test_numpy_arrays_krylov_property():
    """Affine map in R^n: KAIN with full history converges in n + 1 steps or fewer."""
    rng = np.random.default_rng(0)
    n = 20
    M = rng.standard_normal((n, n))
    M *= 0.95 / max(abs(np.linalg.eigvals(M)))
    c = rng.standard_normal(n)
    kain = KAIN(history=n + 2)
    x = np.zeros(n)
    for _ in range(n + 1):
        x = x + kain.accelerate(x, M @ x + c - x)
    assert np.linalg.norm(M @ x + c - x) < 1.0e-10
