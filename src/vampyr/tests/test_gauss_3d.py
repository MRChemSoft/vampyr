import numpy as np
import pytest
from scipy.special import erf

from vampyr import vampyr3d as vp

numprec = 1.0e-10


def test_GaussFunc():
    beta = 100.0
    alpha = (np.pi / beta) ** (3.0 / 2.0)
    r_0 = [0.25, 0.25, 0.25]
    r_1 = [0.25, 0.25, 0.35]
    f = vp.GaussFunc(alpha=alpha, beta=beta, position=r_0)
    ref = alpha * np.exp(-1.0)
    assert f(r_0) == alpha
    assert f(r_1) == pytest.approx(ref, rel=numprec)
    assert f.coef() == alpha
    assert f.pos() == r_0
    assert f.exp() == beta
    assert f.pow(dim=2) == 0


def test_GaussDerivative():
    beta = 100.0
    alpha = (np.pi / beta) ** (3.0 / 2.0)
    r_0 = [0.25, 0.25, 0.25]
    r_1 = [0.25, 0.25, 0.35]
    f = vp.GaussFunc(alpha=alpha, beta=beta, position=r_0)
    df = f.differentiate(dir=2)
    ref = -(2.0 / 10.0) * alpha * beta * np.exp(-1.0)
    assert df(r_0) == 0.0
    assert df(r_1) == pytest.approx(ref, rel=numprec)


def test_GaussOverlap():
    b1 = 10.0
    b2 = 20.0
    r1 = [0.00, 0.00, 0.00]
    r2 = [0.25, 0.25, 0.25]
    f1 = vp.GaussFunc(beta=b1, position=r1)
    f2 = vp.GaussFunc(beta=b2, position=r2)
    p = b1 + b2
    mu = b1 * b2 / p
    R12 = sum([(x1 - x2) ** 2 for x1, x2 in zip(r1, r2)])
    ref = (np.pi / p) ** (3.0 / 2.0) * np.exp(-mu * R12)
    assert f1.overlap(f2) == pytest.approx(ref, rel=numprec)


def test_GaussNorm():
    beta = 10.0
    f = vp.GaussFunc(beta=beta)
    ref = (np.pi / (2.0 * beta)) ** (3.0 / 2.0)
    assert f.squaredNorm() == pytest.approx(ref, rel=numprec)
    assert f.squaredNorm() == f.overlap(f)


def test_GaussEnergy():
    beta = 100.0
    alpha = (np.pi / beta) ** (3.0 / 2.0)
    f = vp.GaussFunc(alpha=alpha, beta=beta)
    ref = np.sqrt(2.0 * beta / np.pi)
    assert f.calcCoulombEnergy(f) == pytest.approx(ref, rel=numprec)


def test_GaussExp():
    b0 = 10.0
    b1 = 20.0
    r0 = [0.1, 0.1, 0.1]
    r1 = [-0.1, -0.1, -0.1]
    f0 = vp.GaussFunc(beta=b0, position=r0)
    f1 = vp.GaussFunc(beta=b1, position=r1)
    fexp = vp.GaussExp()
    fexp.append(f0)
    fexp.append(f1)
    ref = f0(r0) + f1(r0)
    assert fexp.size() == 2
    assert fexp.func(term=0).exp() == b0
    assert fexp.func(term=1).exp() == b1
    assert fexp(r0) == pytest.approx(ref, rel=numprec)


def test_GaussExpEnergy():
    b0 = 10.0
    b1 = 20.0
    r0 = [0.1, 0.1, 0.1]
    r1 = [-0.1, -0.1, -0.1]
    f0 = vp.GaussFunc(beta=b0, position=r0)
    f1 = vp.GaussFunc(beta=b1, position=r1)
    fexp = vp.GaussExp()
    fexp.append(f0)
    fexp.append(f1)
    ref = f0.calcCoulombEnergy(f0)
    ref += f0.calcCoulombEnergy(f1)
    ref += f1.calcCoulombEnergy(f0)
    ref += f1.calcCoulombEnergy(f1)
    assert fexp.calcCoulombEnergy() == pytest.approx(ref, rel=numprec)


def test_GaussExpNorm():
    b0 = 10.0
    b1 = 20.0
    r0 = [0.1, 0.1, 0.1]
    r1 = [-0.1, -0.1, -0.1]
    f0 = vp.GaussFunc(beta=b0, position=r0)
    f1 = vp.GaussFunc(beta=b1, position=r1)
    fexp = vp.GaussExp()
    fexp.append(f0)
    fexp.append(f1)
    ref = f0.squaredNorm() + 2.0 * f0.overlap(f1) + f1.squaredNorm()
    assert fexp.squaredNorm() == pytest.approx(ref, rel=numprec)


def test_GaussExpDerivative():
    b0 = 10.0
    b1 = 20.0
    r0 = [0.1, 0.1, 0.1]
    r1 = [-0.1, -0.1, -0.1]
    r2 = [0.0, 0.0, 0.0]
    f0 = vp.GaussFunc(beta=b0, position=r0)
    f1 = vp.GaussFunc(beta=b1, position=r1)
    fexp = vp.GaussExp()
    fexp.append(f0)
    fexp.append(f1)
    df0 = f0.differentiate(dir=2)
    df1 = f1.differentiate(dir=2)
    dfexp = fexp.differentiate(dir=2)
    ref = df0(r2) + df1(r2)
    assert dfexp(r2) == pytest.approx(ref, rel=numprec)


def test_GaussFuncAnisotropic():
    beta = [0.5, 2.0, 3.0]
    r0 = [0.1, -0.2, 0.3]
    f = vp.GaussFunc(beta=beta, alpha=1.5, position=r0)
    assert [f.exp(d) for d in range(3)] == beta
    r = [0.4, 0.1, -0.2]
    ref = 1.5 * np.exp(-sum(b * (x - x0) ** 2 for b, x, x0 in zip(beta, r, r0)))
    assert f(r) == pytest.approx(ref, rel=numprec)
    assert f.squaredNorm() == pytest.approx(
        1.5**2 * np.prod([np.sqrt(np.pi / (2 * b)) for b in beta]), rel=numprec
    )


def test_GaussFuncZeroExponent():
    # constant along x: exp(-g (y^2 + z^2)), projected on [-8, 8]^3
    g = 0.7
    r0 = [0.4, 0.25, -0.5]
    f = vp.GaussFunc(beta=[0.0, g, g], alpha=1.0, position=r0)
    with pytest.raises(RuntimeError):
        f.squaredNorm()
    world = vp.BoundingBox(scale=-3, corner=[-1, -1, -1], nboxes=[2, 2, 2])
    mra = vp.MultiResolutionAnalysis(box=world, order=7)
    tree = vp.FunctionTree(mra)
    vp.advanced.build_grid(out=tree, inp=f)
    vp.advanced.project(prec=1.0e-6, out=tree, inp=f)
    for r in ([7.9, 0.3, -0.6], [-7.9, 1.0, 0.2], [0.0, 0.0, 0.0]):
        ref = np.exp(-g * ((r[1] - r0[1]) ** 2 + (r[2] - r0[2]) ** 2))
        assert tree(r) == pytest.approx(ref, abs=1.0e-5)

    def I(a, y0, L=8.0):
        return (
            0.5
            * np.sqrt(np.pi / a)
            * (erf(np.sqrt(a) * (L - y0)) + erf(np.sqrt(a) * (L + y0)))
        )

    assert tree.integrate() == pytest.approx(
        16.0 * I(g, r0[1]) * I(g, r0[2]), rel=1.0e-6
    )
