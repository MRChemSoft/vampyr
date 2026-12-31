# Change Log

Very Accurate Multiresolution Python Routines ([VAMPyR]) package.
VAMPyR contains Python bindings to the [MRCPP] library, generated
through [pybind11].

VAMPyR is developed at the [Hylleraas Centre for Quantum Molecular Sciences] at
[UiT - The Arctic University of Norway].
The project was initiated by Magnar Bjørgve (@bjorgve), with contributions from
Evelin Battistella (@evelinbatt), Stig Rune Jensen (@stigrj), and Roberto Di
Remigio (@robertodr)

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog], and this project adheres to [Semantic Versioning].

## [Unreleased]

### Added

- `SeparableConvolution` (1D, 2D, 3D): convolution with a sum of separable terms with a
  different 1D factor in each direction. Factors can be Gaussian sums, general 1D kernels
  (`Kernel1D`, a 1D `FunctionTree`, a Python callable) or `None` for the exact identity
  (`identity_depth`). Kernel builders `slater1d_gauss_exp`, `slater1d_function`,
  `slater1d_kernel` (1D) and `slater1d_kernel_3d` (3D).
- Partial products in 3D: `partial_dot` (3D x 2D -> 1D), `outer`, `outer_sum`, `add_outer`
  (1D x 2D -> 3D), and the matching `line_mra` and `plane_mra`.
- `GaussFunc` with one exponent per direction; a zero exponent makes the function constant in
  that direction.

These were introduced for strong magnetic fields, see E. Dinvay, arXiv:2612.41066. They need
an MRCPP that contains `SeparableConvolution` and `partial_products.h`.

## [0.2rc0]

Second release candidate, major reVAMP of the API.

## [0.1.0rc0]

First release candidate of VAMPyR.

[Unreleased]: https://github.com/MRChemSoft/vampyr/compare/v0.2rc0...HEAD

[0.1.0rc0]: https://github.com/MRChemSoft/vampyr/releases/tag/v0.1.0rc0
[0.2rc0]: https://github.com/MRChemSoft/vampyr/releases/tag/v0.2rc0

[Keep a Changelog]: https://keepachangelog.com/en/1.0.0/
[Semantic Versioning]: https://semver.org/spec/v2.0.0.html

[VAMPyR]: https://github.com/MRChemSoft/vampyr
[MRCPP]: https://mrcpp.readthedocs.io
[pybind11]: https://pybind11.readthedocs.io
[Hylleraas Centre for Quantum Molecular Sciences]: https://www.mn.uio.no/hylleraas/english/
[UiT - The Arctic University of Norway]: http://en.uit.no/
