"""Partial products: partial_dot (3D x 2D -> 1D), outer / outer_sum / add_outer (1D x 2D -> 3D),
line_mra / plane_mra, and as an application the projection on the lowest Landau level (LLL)
and its resolvent,

    P0 phi = sum_{m <= m_max} chi_m(x, y) [R_z(mu0) c_m](z),  c_m(z) = int conj(chi_m) phi dx dy,
    mu0 = sqrt(2 (B/2 - z_shift)),  R_z(mu) = (-1/2 d^2/dz^2 + mu^2/2)^{-1},

with chi_m the normalized LLL functions centred at any origin (field along z).
"""

import math

import pytest
from scipy.special import erfcx

from vampyr import vampyr1d as vp1
from vampyr import vampyr2d as vp2
from vampyr import vampyr3d as vp3

PREC = 1.0e-5
MRA = vp3.MultiResolutionAnalysis(order=7, box=[-8, 8])
MRA1 = vp3.line_mra(MRA, 2)
MRA2 = vp3.plane_mra(MRA, 2)
P3 = vp3.ComplexScalingProjector(MRA, PREC / 10)
P2 = vp2.ComplexScalingProjector(MRA2, PREC / 10)
P1 = vp1.ComplexScalingProjector(MRA1, PREC / 10)


def chi_value(m, B, x, y, origin=(0.0, 0.0)):
    """sqrt(w^(m+1)/(pi m!)) ((x - Ox) - i (y - Oy))^m e^{-w rho^2/2}, w = B/2 (B along +z)."""
    w = 0.5 * B
    u, v = x - origin[0], y - origin[1]
    nrm = math.sqrt(w ** (m + 1) / (math.pi * math.factorial(m)))
    return nrm * complex(u, -v) ** m * math.exp(-0.5 * w * (u * u + v * v))


def chi_trees(B, m_max, origin=(0.0, 0.0)):
    return [
        P2(lambda r, m=m: chi_value(m, B, r[0], r[1], origin)) for m in range(m_max + 1)
    ]


def r_gauss(mu, z):
    """R_z(mu) e^{-z^2}, analytic: (sqrt(pi)/(2 mu)) e^{mu^2/4} [e^{-mu z} erfc(mu/2 - z) + e^{mu z} erfc(mu/2 + z)],
    even in z; the second term as e^{-z^2} erfcx(mu/2 + z) (no overflow)."""
    z = abs(z)
    if z > 50.0:
        return 0.0
    t1 = math.exp(0.25 * mu * mu - mu * z) * math.erfc(0.5 * mu - z)
    t2 = math.exp(-z * z) * erfcx(0.5 * mu + z)
    return math.sqrt(math.pi) / (2.0 * mu) * (t1 + t2)


def lll_apply(
    phi, B, z_shift, m_max, origin=(0.0, 0.0), prec=PREC, chis=None, resolvent=True
):
    """Reference LLL apply sum_m chi_m (x) R_z(mu0) c_m (resolvent=False: the projection Pi)."""
    if chis is None:
        chis = chi_trees(B, m_max, origin)
    cs = vp3.partial_dot(chis, phi, 2)
    if resolvent:
        mu0 = math.sqrt(2.0 * (0.5 * B - z_shift))
        R = vp1.SeparableConvolution(MRA1, vp1.slater1d_kernel(mu0), prec)
        cs = [R(c) for c in cs]
    return vp3.outer_sum([1.0 + 0.0j] * len(cs), cs, chis, MRA, prec, 2)


def cnorm(f):
    return math.sqrt(f.squaredNorm())


def cdot(a, b):
    """<a, b> = int conj(a) b for complex 3D trees."""
    return vp3.dot(a, b)


def rel(a, b):
    return cnorm(a - b) / cnorm(b)


def random_phi():
    gs = [
        ((0.4, -0.3, 0.2), 0.9, 1.0 + 0.5j),
        ((-1.1, 0.6, -0.5), 0.5, -0.4 + 0.8j),
        ((0.8, 1.2, 1.0), 1.6, 0.3 - 0.2j),
    ]

    def f(r):
        s = 0.0j
        for c, a, w in gs:
            d2 = sum((r[i] - c[i]) ** 2 for i in range(3))
            s += (
                w
                * math.exp(-a * d2)
                * complex(
                    math.cos(0.7 * r[0] - 0.3 * r[2]), math.sin(0.7 * r[0] - 0.3 * r[2])
                )
            )
        return s

    return P3(f)


# ------------------------------------------------------------------ partial_dot / outer
def test_partial_dot_separable_and_batched():
    g = lambda x, y: math.exp(-((x - 0.3) ** 2 + 0.5 * (y + 0.2) ** 2))
    h = lambda z: math.exp(-2.0 * (z - 0.4) ** 2) * complex(
        math.cos(0.7 * z), math.sin(0.7 * z)
    )
    phi = P3(lambda r: g(r[0], r[1]) * h(r[2]))
    chis = chi_trees(2.0, 2)
    s = [vp2.dot(chi, P2(lambda r: complex(g(r[0], r[1]), 0.0))) for chi in chis]
    single = [vp3.partial_dot(chi, phi, 2) for chi in chis]
    batched = vp3.partial_dot(chis, phi, 2)
    for m in range(3):
        ref = P1(lambda r, m=m: s[m] * h(r[0]))
        assert rel(single[m], ref) < 10 * PREC
        assert cnorm(batched[m] - single[m]) < 1e-12 * cnorm(single[m])


def test_partial_dot_real_trees():
    phi = vp3.ScalingProjector(MRA, PREC / 10)(
        lambda r: math.exp(-(r[0] ** 2 + 2 * r[1] ** 2 + 0.5 * (r[2] - 1) ** 2))
    )
    chi = vp2.ScalingProjector(MRA2, PREC / 10)(
        lambda r: math.exp(-(r[0] ** 2 + r[1] ** 2))
    )
    c = vp3.partial_dot(chi, phi)
    assert isinstance(c, vp1.FunctionTree)
    s = math.pi / math.sqrt(6.0)
    for z in (-2.0, 0.0, 1.0, 2.5):
        assert abs(c([z]) - s * math.exp(-0.5 * (z - 1) ** 2)) < 1e-6


def test_outer_outer_sum_add_outer():
    B = 4.0
    c0 = P1(lambda r: complex(math.exp(-r[0] ** 2), 0.0))
    c1 = P1(lambda r: complex(0.0, math.exp(-2.0 * (r[0] - 0.5) ** 2)))
    x0, x2 = chi_trees(B, 2)[0], chi_trees(B, 2)[2]
    w0, w1 = 0.5 + 0.0j, -1.0 + 2.0j
    ref = P3(
        lambda r: w0 * math.exp(-r[2] ** 2) * chi_value(0, B, r[0], r[1])
        + w1 * 1j * math.exp(-2.0 * (r[2] - 0.5) ** 2) * chi_value(2, B, r[0], r[1])
    )
    one = vp3.outer(c0, x0, MRA, PREC)
    ref0 = P3(lambda r: math.exp(-r[2] ** 2) * chi_value(0, B, r[0], r[1]))
    assert rel(one, ref0) < 10 * PREC
    s = vp3.outer_sum([w0, w1], [c0, c1], [x0, x2], MRA, PREC)
    assert rel(s, ref) < 10 * PREC
    a = vp3.outer(c0, x0, MRA, PREC)
    a = a * w0
    vp3.add_outer(a, w1, c1, x2, PREC)
    assert rel(a, ref) < 10 * PREC


# ------------------------------------------------------------------ LLL projection (application)
@pytest.mark.parametrize("origin", [(0.0, 0.0), (0.7, -0.3)])
def test_lll_projection_idempotent_hermitian(origin):
    B, m_max = 2.0, 6
    chis = chi_trees(B, m_max, origin)
    phi, psi = random_phi(), P3(
        lambda r: complex(math.exp(-0.6 * sum(x * x for x in r)), 0.2 * r[1])
        * math.exp(-0.3 * r[2] ** 2)
    )
    Pphi = lll_apply(phi, B, 0.0, m_max, origin, chis=chis, resolvent=False)
    PPphi = lll_apply(Pphi, B, 0.0, m_max, origin, chis=chis, resolvent=False)
    assert cnorm(PPphi - Pphi) < 10 * PREC * cnorm(phi)
    Ppsi = lll_apply(psi, B, 0.0, m_max, origin, chis=chis, resolvent=False)
    herm = abs(cdot(psi, Pphi) - cdot(Ppsi, phi))
    assert herm < 10 * PREC * cnorm(psi) * cnorm(phi)


@pytest.mark.parametrize("origin", [(0.0, 0.0), (0.7, -0.3)])
def test_lll_apply_on_landau_level(origin):
    """P0 (chi_m h) = chi_m R_z(mu0) h for m <= m_max; 0 for m > m_max (here m = 5 > m_max = 3)."""
    B, m_max, z_shift = 2.0, 3, -0.5
    mu0 = math.sqrt(2.0 * (0.5 * B - z_shift))
    chis = chi_trees(B, m_max, origin)
    for m in (0, 2, 5):
        phi = P3(
            lambda r, m=m: chi_value(m, B, r[0], r[1], origin) * math.exp(-r[2] ** 2)
        )
        out = lll_apply(phi, B, z_shift, m_max, origin, chis=chis)
        if m <= m_max:
            ref = P3(
                lambda r, m=m: chi_value(m, B, r[0], r[1], origin) * r_gauss(mu0, r[2])
            )
            assert rel(out, ref) < 10 * PREC
        else:
            assert cnorm(out) < 10 * PREC * cnorm(phi)


@pytest.mark.parametrize("dir", [0, 1, 2])
def test_partial_dot_and_outer_every_direction(dir):
    """Closed form: phi = e^{-sum_d e_d r_d^2}, chi = e^{-p u^2 - q v^2} (u < v the other two
    directions) gives c(z) = pi / sqrt((e_u + p)(e_v + q)) e^{-e_dir z^2}; outer(c, chi) rebuilds
    the separable product."""
    e, p, q = [1.0, 2.0, 0.5], 0.7, 1.6
    u, v = [d for d in range(3) if d != dir]
    mra1, mra2 = vp3.line_mra(MRA, dir), vp3.plane_mra(MRA, dir)
    phi = vp3.ScalingProjector(MRA, PREC / 10)(
        lambda r: math.exp(-sum(e[d] * r[d] ** 2 for d in range(3)))
    )
    chi = vp2.ScalingProjector(mra2, PREC / 10)(
        lambda r: math.exp(-p * r[0] ** 2 - q * r[1] ** 2)
    )
    c = vp3.partial_dot(chi, phi, dir)
    s = math.pi / math.sqrt((e[u] + p) * (e[v] + q))
    for z in (-2.0, -0.5, 0.0, 0.7, 2.5):
        assert abs(c([z]) - s * math.exp(-e[dir] * z * z)) < 1e-6 * s
    back = vp3.outer(c, chi, MRA, PREC, dir)
    ref = vp3.ScalingProjector(MRA, PREC / 10)(
        lambda r: s * math.exp(-e[dir] * r[dir] ** 2 - p * r[u] ** 2 - q * r[v] ** 2)
    )
    d = back - ref
    assert math.sqrt(d.squaredNorm()) < 10 * PREC * math.sqrt(ref.squaredNorm())
