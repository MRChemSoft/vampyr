"""General 1D kernels in SeparableConvolution: the 1D resolvent R(mu) = (-1/2 d^2/dz^2 + mu^2/2)^{-1}
(kernel e^{-mu|z|}/mu) as a directly projected function, a Python callable, a 1D FunctionTree and a
Gaussian sum, in 1D and along one axis of 3D, against the analytic R(mu) e^{-z^2}.
"""

import math

import pytest
from scipy.special import erfcx

from vampyr import vampyr1d as vp1
from vampyr import vampyr3d as vp3

PREC = 1.0e-5
MRA = vp3.MultiResolutionAnalysis(order=7, box=[-8, 8])
MRA1 = vp1.MultiResolutionAnalysis(order=7, box=[-8, 8])


def r_gauss(mu, z):
    """R_z(mu) e^{-z^2}, analytic: (sqrt(pi)/(2 mu)) e^{mu^2/4} [e^{-mu z} erfc(mu/2 - z) + e^{mu z} erfc(mu/2 + z)],
    even in z; the second term as e^{-z^2} erfcx(mu/2 + z) (no overflow)."""
    z = abs(z)
    if z > 50.0:
        return 0.0
    t1 = math.exp(0.25 * mu * mu - mu * z) * math.erfc(0.5 * mu - z)
    t2 = math.exp(-z * z) * erfcx(0.5 * mu + z)
    return math.sqrt(math.pi) / (2.0 * mu) * (t1 + t2)


# ------------------------------------------------------------------ general 1D kernels
@pytest.mark.parametrize("mu", [0.5, 2.0])
def test_slater1d_kernel(mu):
    f = vp1.ScalingProjector(MRA1, PREC / 10)(lambda r: math.exp(-r[0] ** 2))
    R = vp1.SeparableConvolution(MRA1, vp1.slater1d_kernel(mu), PREC)
    g = R(f)
    zs = [-4.0 + 0.37 * i for i in range(23)]
    err = max(abs(g([z]) - r_gauss(mu, z)) for z in zs) / max(
        r_gauss(mu, z) for z in zs
    )
    assert err < 10 * PREC
    # the same kernel as a Python callable (with width), and as a 1D tree on another MRA
    Rp = vp1.SeparableConvolution(
        MRA1, [(1.0, [(lambda x: math.exp(-mu * abs(x)) / mu, 1.0 / mu)])], PREC
    )
    assert vp1.dot(Rp(f) - g, Rp(f) - g) < (10 * PREC) ** 2 * g.squaredNorm()
    kmra = vp1.MultiResolutionAnalysis(order=9, box=[-32, 32])
    kt = vp1.ScalingProjector(kmra, PREC / 100)(
        lambda r: math.exp(-mu * abs(r[0])) / mu
    )
    Rt = vp1.SeparableConvolution(MRA1, [(1.0, [(kt, 1.0 / mu)])], PREC)
    d = Rt(f) - g
    assert math.sqrt(d.squaredNorm()) < 10 * PREC * math.sqrt(g.squaredNorm())
    # Gaussian-sum version
    Rg = vp1.SeparableConvolution(
        MRA1, [(1.0, [vp1.slater1d_gauss_exp(mu, PREC / 10)])], PREC
    )
    d = Rg(f) - g
    assert math.sqrt(d.squaredNorm()) < 10 * PREC * math.sqrt(g.squaredNorm())


def test_slater1d_kernel_3d():
    mu = 2.0
    R = vp3.SeparableConvolution(
        MRA, vp3.slater1d_kernel_3d(mu, 2), PREC, identity_depth=8
    )
    P = vp3.ScalingProjector(MRA, PREC / 10)
    f = P(lambda r: math.exp(-((r[0] - 0.1) ** 2 + 2 * (r[1] - 0.1) ** 2) - r[2] ** 2))
    ref = P(
        lambda r: math.exp(-((r[0] - 0.1) ** 2 + 2 * (r[1] - 0.1) ** 2))
        * r_gauss(mu, r[2])
    )
    d = R(f) - ref
    assert math.sqrt(d.squaredNorm()) < 10 * PREC * math.sqrt(ref.squaredNorm())


def test_kernel_given_as_function_tree():
    """A Gaussian kernel e^{-b x^2} as a 1D FunctionTree (bare and with a width hint) and as a
    Kernel1D gives the same result as the GaussExp factor and the analytic convolution."""
    b, a = 3.0, 2.0
    f = vp1.ScalingProjector(MRA1, PREC / 10)(lambda r: math.exp(-a * r[0] ** 2))
    kmra = vp1.MultiResolutionAnalysis(order=9, box=[-16, 16])
    kt = vp1.ScalingProjector(kmra, PREC / 100)(lambda r: math.exp(-b * r[0] ** 2))
    g = vp1.GaussExp()
    g.append(vp1.GaussFunc(beta=b, alpha=1.0))
    ref = vp1.ScalingProjector(MRA1, PREC / 10)(
        lambda r: math.sqrt(math.pi / (a + b)) * math.exp(-a * b / (a + b) * r[0] ** 2)
    )
    for factor in (
        kt,
        (kt, 1.0 / math.sqrt(b)),
        vp1.Kernel1D(lambda x: math.exp(-b * x * x), 0.5),
        g,
    ):
        out = vp1.SeparableConvolution(MRA1, [(1.0, [factor])], PREC)(f)
        d = out - ref
        assert math.sqrt(d.squaredNorm()) < 10 * PREC * math.sqrt(ref.squaredNorm())
    # the same tree as the x factor of a 3D kernel with the identity in y and z
    f3 = vp3.ScalingProjector(MRA, PREC / 10)(
        lambda r: math.exp(-a * r[0] ** 2 - (r[1] ** 2 + r[2] ** 2))
    )
    ref3 = vp3.ScalingProjector(MRA, PREC / 10)(
        lambda r: math.sqrt(math.pi / (a + b))
        * math.exp(-a * b / (a + b) * r[0] ** 2 - (r[1] ** 2 + r[2] ** 2))
    )
    out3 = vp3.SeparableConvolution(MRA, [(1.0, [kt, None, None])], PREC)(f3)
    d3 = out3 - ref3
    assert math.sqrt(d3.squaredNorm()) < 10 * PREC * math.sqrt(ref3.squaredNorm())
