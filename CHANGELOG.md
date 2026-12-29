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

- `write_cube` writes a three-dimensional function tree to a Gaussian cube file.
- `evaluate` in `vampyr1d`, `vampyr2d` and `vampyr3d` gives the values of a function tree
  at many points, fast and in parallel.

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
