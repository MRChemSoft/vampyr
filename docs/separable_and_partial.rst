Separable convolutions and partial products
===========================================

These operations act on functions of different dimension or apply a
convolution in some directions only. They were introduced for the
multiwavelet treatment of strong magnetic fields :cite:`Dinvay2026-mf`
(`arXiv:2612.41066 <https://arxiv.org/abs/2612.41066>`_).

Separable convolution
---------------------

``SeparableConvolution(mra, kernel, prec)`` is the convolution with

.. math::

   K(\mathbf{r}) = \sum_t c_t \prod_{d} F_{t,d}(r_d),

given as a list of ``(c_t, [F_0, F_1, ...])``. Each factor is a
``vampyr1d.GaussExp``, a general 1D kernel (a ``vampyr1d.Kernel1D``, a 1D
``FunctionTree``, a Python callable, or a tuple ``(kernel, width)`` with a width
hint), or ``None`` for the exact identity in that direction. No :math:`4\pi` or
other factor is applied.

The 1D resolvent :math:`R(\mu) = (-\tfrac12 \partial_z^2 + \tfrac12 \mu^2)^{-1}`,
with kernel :math:`e^{-\mu|z|}/\mu`, applied along :math:`z` of a 3D function:

.. code-block:: python

   import math
   from vampyr import vampyr3d as vp3

   mra = vp3.MultiResolutionAnalysis(order=7, box=[-8, 8])
   prec = 1.0e-5
   f = vp3.ScalingProjector(mra, prec)(lambda r: math.exp(-(r[0]**2 + r[1]**2 + r[2]**2)))

   R = vp3.SeparableConvolution(mra, vp3.slater1d_kernel_3d(mu=2.0, dir=2), prec, identity_depth=8)
   g = R(f)   # g(x, y, z) = int e^{-2|z - z'|}/2 f(x, y, z') dz'

An anisotropic Gaussian kernel with the identity in :math:`x`:

.. code-block:: python

   from vampyr import vampyr1d as vp1

   def gauss(beta):
       g = vp1.GaussExp()
       g.append(vp1.GaussFunc(beta=beta, alpha=1.0))
       return g

   S = vp3.SeparableConvolution(mra, [(1.0, [None, gauss(1.0), gauss(3.0)])], prec)
   h = S(f)

For a term with identity directions, ``identity_depth`` must cover the depth
of the input in those directions; applying the operator to a finer input
raises ``RuntimeError``.

Partial products
----------------

For a 3D function :math:`\phi`, a 2D function :math:`\chi` in the two
directions other than ``dir`` and a 1D function :math:`c` in direction ``dir``:

* ``partial_dot(chi, phi, dir)``: :math:`c(z) = \int \overline{\chi(x, y)}\,\phi(x, y, z)\,dx\,dy`
  (also for a list of :math:`\chi`, reading :math:`\phi` once);
* ``outer(c, chi, mra, prec, dir)``: :math:`c(z)\,\chi(x, y)`;
* ``outer_sum(coefs, cs, chis, mra, prec, dir)``: :math:`\sum_m w_m c_m(z)\chi_m(x, y)` as one tree;
* ``add_outer(out, coef, c, chi, prec, dir)``: ``out += coef * c * chi`` in place;
* ``line_mra(mra, dir)``, ``plane_mra(mra, dir)``: the 1D and 2D MRAs that match ``mra``.

All products are exact in the multiwavelet basis and work for real and
complex trees.

.. code-block:: python

   from vampyr import vampyr2d as vp2

   mra2 = vp3.plane_mra(mra, 0)
   chi = vp2.ScalingProjector(mra2, prec)(lambda r: math.exp(-(r[0]**2 + r[1]**2)))
   c = vp3.partial_dot(chi, f, 0)        # c(x) = int chi(y, z) f(x, y, z) dy dz; c([0.0]) = pi/2
   back = vp3.outer(c, chi, mra, prec, 0)
