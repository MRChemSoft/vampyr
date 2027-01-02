# First divergent collapse choices (frozen helium)

eta=0 path: 604 collapses, 257 states where eta=0 and eta=1 choose differently. Poisson main eps 1e-06, tight eps 1e-07.

| k | why | class | eta0 parent | eta1 parent | p2 eta0 | p2 eta1 | ΔE eta0 (main) | ΔE eta1 (main) | ΔE₁−ΔE₀ main | tight | change | threshold | resolved | identity ΔE₁−ΔE₀ | |ΔV| eta0 | |ΔV| eta1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | first | symmetry-equivalent sites (tied score) | (-2, 1, -2, -2) | (-2, 1, 1, -2) | 1.31e-36 | 1.31e-36 | 0 | 0 | 0 | 0 | 0 | 4.22e-12 | no | -1.84e-34 | 0 | 0 |
| 1 | first | symmetry-equivalent sites (tied score) | (-2, 1, -2, 1) | (-2, 1, 1, -2) | 1.31e-36 | 1.31e-36 | 0 | 0 | 0 | 0 | 0 | 4.22e-12 | no | -2.19e-34 | 0 | 0 |
| 4 | first | symmetry-equivalent sites (tied score) | (-2, -1, -2, -2) | (-2, -1, -2, 1) | 1.19e-29 | 1.19e-29 | 0 | 0 | 0 | 0 | 0 | 4.21e-12 | no | -4.4e-31 | 0 | 0 |
| 151 | first after 25% | different decision | (-1, -1, 1, -2) | (2, -2, -1, -3) | 1.2e-18 | 1.47e-18 | 0 | 0 | 0 | 2.22e-16 | 2.22e-16 | 3.65e-12 | no | 3.29e-20 | 5.39e-22 | 4.34e-15 |
| 312 | first after 50% | different decision | (-1, 0, 1, 1) | (2, -2, 0, -2) | 1.32e-17 | 1.98e-17 | 0 | 2.22e-16 | 2.22e-16 | 2.22e-16 | 0 | 2.93e-12 | no | -9.94e-20 | 3.59e-21 | 6.14e-15 |
| 454 | first after 75% | symmetry-equivalent sites (tied score) | (1, 0, 0, -1) | (1, 0, 0, 0) | 5.19e-16 | 5.19e-16 | 0 | 2.22e-16 | 2.22e-16 | -2.22e-16 | -4.44e-16 | 2.1e-12 | no | 1.3e-19 | 4.88e-15 | 5.27e-15 |

Distinct candidates of the same list at the first divergent state (quartiles of the eta=0 ranking, fixed before computing energies):

| pair | parent a | parent b | ΔE_b−ΔE_a main | tight | change | threshold | resolved |
|---|---|---|---|---|---|---|---|
| q25_rank115-eta0 | (-2, 1, -2, -2) | (0, 0, 1, -3) | 0 | 0 | 0 | 4.22e-12 | no |
| q50_rank230-eta0 | (-2, 1, -2, -2) | (-2, -1, 0, 1) | 0 | -2.22e-16 | -2.22e-16 | 4.22e-12 | no |
| q75_rank344-eta0 | (-2, 1, -2, -2) | (2, -5, 0, -2) | 0 | 2.22e-16 | 2.22e-16 | 4.22e-12 | no |
| q100_rank459-eta0 | (-2, 1, -2, -2) | (1, -2, -2, -2) | -2.22e-16 | 0 | 2.22e-16 | 4.22e-12 | no |

Criterion: a paired difference is resolved only if |Δ| > 3·max(|change on tightening Poisson|, roundoff estimate ε·|E|·√n).
