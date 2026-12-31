import numpy as np
import pytest
from scipy.special import erfc

from vampyr import vampyr1d as vp1
from vampyr import vampyr3d as vp

# Same setup as MRCPP tests/operators/separable_convolution.cpp. The CPP_* reference
# numbers were computed with the same kernels in C++; f has the same grid as in C++
# (872 nodes), so the results agree to rounding.
prec = 1.0e-5
a = 2.0
r0 = [0.2, 0.05, -0.1]
world = vp.BoundingBox(scale=-3, corner=[-1, -1, -1], nboxes=[2, 2, 2])  # [-8, 8]^3
mra = vp.MultiResolutionAnalysis(box=world, order=5)

f_func = vp.GaussFunc(beta=a, alpha=(a / np.pi) ** 1.5, position=r0)
f_tree = vp.FunctionTree(mra)
vp.advanced.build_grid(out=f_tree, inp=f_func)
vp.advanced.project(prec=prec, out=f_tree, inp=f_func)

CPP_TWO_TERM_NORM = 2.715295606036061e-01  # mu = 1.5, t = 1e-2
CPP_TWO_TERM_INT = 8.888783114517254e-01
CPP_ANISO_NORM = 3.862043626010778e-01
CPP_ANISO_INT = -9.585268840175988e-02
CPP_EXACT_NORM = 2.717341358329151e-01  # mu = 1.5, identity in y, z
CPP_EXACT_INT = 8.888783226888222e-01
CPP_IDX_NORM = 2.570125580374437e-01  # -0.5 * I (x) e^{-y^2} (x) e^{-3 z^2}
CPP_IDX_INT = -9.068996842022986e-01


def gauss_exp(beta, alpha=1.0):
    g = vp1.GaussExp()
    g.append(vp1.GaussFunc(beta=beta, alpha=alpha))
    return g


def test_slater1d_gauss_exp():
    mu = 1.3
    X = vp1.slater1d_gauss_exp(mu=mu, prec=1.0e-6)
    assert X.size() == 45
    # pointwise error of the fit is about 1e-10 / mu for |x| > 0.01 at prec 1e-6
    for x in [0.05, 0.5, 2.0, 5.0]:
        assert X([x]) == pytest.approx(np.exp(-mu * x) / mu, rel=0.0, abs=1.0e-9 / mu)


def heat_kernel_1d(t):
    # normalized g_t(y) = (2 pi t)^{-1/2} e^{-y^2/(2t)}, the kernel of e^{t Delta/2}
    return gauss_exp(1.0 / (2.0 * t), 1.0 / np.sqrt(2.0 * np.pi * t))


def slater_two_term_kernel(mu, t, prec):
    # X_mu(x) (2 g_t(y) g_t(z) - g_2t(y) g_2t(z)): two terms sharing the x factor
    X = vp1.slater1d_gauss_exp(mu=mu, prec=prec)
    return [
        (2.0, [X, heat_kernel_1d(t), heat_kernel_1d(t)]),
        (-1.0, [X, heat_kernel_1d(2 * t), heat_kernel_1d(2 * t)]),
    ]


def slater_identity_kernel(mu, prec):
    # X_mu(x) (x) I (x) I
    return [(1.0, [vp1.slater1d_gauss_exp(mu=mu, prec=prec), None, None])]


def slater_gauss(mu, x):
    # (e^{-mu|x|}/mu) * sqrt(a/pi) e^{-a x^2}, exponents combined to avoid overflow
    sa = np.sqrt(a)
    z1, z2 = mu / (2 * sa) - sa * x, mu / (2 * sa) + sa * x
    e1, e2 = np.exp(mu**2 / (4 * a) - mu * x), np.exp(mu**2 / (4 * a) + mu * x)
    p1 = e1 * erfc(z1) if z1 >= 0 else e1 * (2 - erfc(-z1))
    p2 = e2 * erfc(z2) if z2 >= 0 else e2 * (2 - erfc(-z2))
    return (p1 + p2) / (2 * mu)


def test_slater_two_term_kernel():
    mu, t = 1.5, 1.0e-2
    kernel = slater_two_term_kernel(mu, t, prec)
    assert len(kernel) == 2
    S = vp.SeparableConvolution(mra, kernel, prec)
    g_tree = S(f_tree)
    assert g_tree.norm() == pytest.approx(CPP_TWO_TERM_NORM, rel=1.0e-12)
    assert g_tree.integrate() == pytest.approx(CPP_TWO_TERM_INT, rel=1.0e-12)

    def heat_gauss(tt, w):
        ap = a / (1 + 2 * a * tt)
        return np.sqrt(ap / np.pi) * np.exp(-ap * w * w)

    def ref(r):
        x, y, z = r[0] - r0[0], r[1] - r0[1], r[2] - r0[2]
        yz = 2 * heat_gauss(t, y) * heat_gauss(t, z)
        yz -= heat_gauss(2 * t, y) * heat_gauss(2 * t, z)
        return slater_gauss(mu, x) * yz

    for r in [r0, [1.0, 0.1, 0.0], [-2.0, 0.0, -0.2]]:
        assert g_tree(r) == pytest.approx(ref(r), rel=1.0e-4, abs=1.0e-6)


def test_anisotropic_terms():
    beta = [[50.0, 0.05, 2.0], [10.0, 3.0, 0.02]]
    kernel = [
        (1.0, [gauss_exp(b) for b in beta[0]]),
        (-0.4, [gauss_exp(b) for b in beta[1]]),
    ]
    S = vp.SeparableConvolution(mra=mra, kernel=kernel, prec=prec)
    g_tree = S(f_tree)
    assert g_tree.norm() == pytest.approx(CPP_ANISO_NORM, rel=1.0e-12)
    assert g_tree.integrate() == pytest.approx(CPP_ANISO_INT, rel=1.0e-12)

    # analytic, per direction: e^{-b u^2} * G_a = sqrt(a/(a+b)) e^{-ab/(a+b) w^2} ...
    def ref(r):
        out = 0.0
        for c, bs in zip([1.0, -0.4], beta):
            term = c * (a / np.pi) ** 1.5
            for d, b in enumerate(bs):
                w = r[d] - r0[d]
                term *= np.sqrt(np.pi / (a + b)) * np.exp(-a * b / (a + b) * w * w)
            out += term
        return out

    for r in [r0, [0.5, 1.0, -0.5], [-0.3, -2.0, 3.0]]:
        assert g_tree(r) == pytest.approx(ref(r), rel=1.0e-4, abs=1.0e-6)


def test_root_reach_constructor_and_apply():
    kernel = slater_two_term_kernel(1.5, 1.0e-2, prec)
    S = vp.SeparableConvolution(mra=mra, kernel=kernel, prec=prec, root=-3, reach=3)
    g_call = S(f_tree)
    g_adv = vp.FunctionTree(mra)
    vp.advanced.apply(prec=prec, out=g_adv, oper=S, inp=f_tree)
    assert g_adv.norm() == pytest.approx(g_call.norm(), rel=1.0e-14)
    assert g_call.norm() == pytest.approx(CPP_TWO_TERM_NORM, rel=1.0e-12)


def test_slater_identity_kernel():
    mu = 1.5
    kernel = slater_identity_kernel(mu, prec)
    assert len(kernel) == 1
    c, factors = kernel[0]
    assert c == 1.0
    assert factors[1] is None and factors[2] is None
    assert factors[0].size() == vp1.slater1d_gauss_exp(mu=mu, prec=prec).size()
    S = vp.SeparableConvolution(mra, kernel, prec)
    assert S.identity_depth() == -1
    assert (
        S.identity_depth(0) == 12
    )  # default rule: depth of the Slater factor at prec 1e-5
    g_tree = S(f_tree)
    assert g_tree.norm() == pytest.approx(CPP_EXACT_NORM, rel=1.0e-12)
    assert g_tree.integrate() == pytest.approx(CPP_EXACT_INT, rel=1.0e-12)

    # explicit identity_depth=-1 is the default rule
    S2 = vp.SeparableConvolution(mra, kernel, prec, identity_depth=-1)
    assert S2(f_tree).norm() == pytest.approx(CPP_EXACT_NORM, rel=1.0e-12)

    # X (x) I (x) I on G_a(x) G_a(y) G_a(z): slater_gauss(x) G_a(y) G_a(z)
    def ref(r):
        x, y, z = r[0] - r0[0], r[1] - r0[1], r[2] - r0[2]
        return slater_gauss(mu, x) * (a / np.pi) * np.exp(-a * (y * y + z * z))

    for r in [r0, [1.0, 0.1, 0.0], [-2.0, 0.0, -0.2]]:
        assert g_tree(r) == pytest.approx(ref(r), rel=1.0e-4, abs=1.0e-6)

    # the two-term form tends to it as t -> 0: rel. diff = sqrt(sum_j C(4,j)(-1)^j/(1+j t a))
    for t in [1.0e-2, 3.0e-3]:
        g_t = vp.SeparableConvolution(mra, slater_two_term_kernel(mu, t, prec), prec)(
            f_tree
        )
        diff = (g_t - g_tree).norm() / g_tree.norm()
        expected = np.sqrt(
            sum(cb / (1 + j * t * a) for j, cb in enumerate([1, -4, 6, -4, 1]))
        )
        assert diff == pytest.approx(expected, rel=0.05)


def test_identity_in_x():
    by, bz = 1.0, 3.0
    kernel = [(-0.5, [None, gauss_exp(by), gauss_exp(bz)])]
    S = vp.SeparableConvolution(mra=mra, kernel=kernel, prec=prec)
    g_tree = S(f_tree)
    assert g_tree.norm() == pytest.approx(CPP_IDX_NORM, rel=1.0e-12)
    assert g_tree.integrate() == pytest.approx(CPP_IDX_INT, rel=1.0e-12)
    assert g_tree.integrate() == pytest.approx(
        -0.5 * np.pi / np.sqrt(by * bz), rel=1.0e-4
    )


def test_identity_depth_too_small_raises():
    b = 300.0

    def narrow(r):
        x, y, z = r[0] - r0[0], r[1] - r0[1], r[2] - r0[2]
        return np.sqrt(a / np.pi) * b / np.pi * np.exp(-a * x * x - b * (y * y + z * z))

    f_narrow = vp.ScalingProjector(mra, prec)(narrow)
    X = vp1.slater1d_gauss_exp(mu=1.5, prec=prec)
    S = vp.SeparableConvolution(mra, [(1.0, [X, None, None])], prec, identity_depth=2)
    with pytest.raises(RuntimeError, match="identity_depth"):
        S(f_narrow)
    S_ok = vp.SeparableConvolution(mra, [(1.0, [X, None, None])], prec)
    assert S_ok(f_narrow).norm() > 0.0


def test_invalid_kernels():
    g = gauss_exp(1.0)
    with pytest.raises(ValueError):
        vp.SeparableConvolution(mra, [(1.0, [g, g])], prec)  # two factors in 3D
    with pytest.raises(ValueError):
        vp.SeparableConvolution(mra, [], prec)
    with pytest.raises(ValueError):
        vp.SeparableConvolution(mra, [(0.0, [g, g, g])], prec)
    with pytest.raises(ValueError):
        vp.SeparableConvolution(mra, [(1.0, [g, vp1.GaussExp(), g])], prec)
    with pytest.raises(ValueError):
        vp.SeparableConvolution(mra, [(1.0, [None, None, None])], prec)
