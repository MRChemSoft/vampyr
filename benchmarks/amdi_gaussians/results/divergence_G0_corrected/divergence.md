# First divergent collapse choices (two Gaussians G0)

eta=0 path: 620 collapses, 265 states where eta=0 and eta=1 choose differently. Poisson main eps 1e-06, tight eps 1e-07.

| k | why | class | eta0 parent | eta1 parent | p2 eta0 | p2 eta1 | ΔE eta0 (main) | ΔE eta1 (main) | ΔE₁−ΔE₀ main | tight | change | threshold | resolved | identity ΔE₁−ΔE₀ | |ΔV| eta0 | |ΔV| eta1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | first | symmetry-equivalent sites (tied score) | (-2, -2, 1, -2) | (-2, -2, -2, 1) | 6.32e-237 | 6.32e-237 | 0 | 0 | 0 | 0 | 0 | 4.27e-12 | no | 4.42e-39 | 0 | 0 |
| 2 | first | symmetry-equivalent sites (tied score) | (-2, -2, 1, 1) | (-2, -2, -2, 1) | 6.32e-237 | 6.32e-237 | 0 | 0 | 0 | 0 | 0 | 4.27e-12 | no | 4.97e-39 | 0 | 0 |
| 4 | first | different decision | (-2, -2, -2, -1) | (-2, 1, -2, -2) | 2.86e-148 | 1.31e-36 | 0 | 0 | 0 | 0 | 0 | 4.26e-12 | no | -5.81e-33 | 0 | 0 |
| 156 | first after 25% | different decision | (2, -4, -4, 0) | (2, -2, -1, -3) | 1.11e-18 | 1.47e-18 | 2.22e-16 | -2.22e-16 | -4.44e-16 | -2.22e-16 | 2.22e-16 | 3.7e-12 | no | 4.94e-20 | 3.52e-15 | 4.69e-15 |
| 328 | first after 50% | different decision | (-1, 0, 1, 1) | (2, -2, 0, -2) | 1.32e-17 | 1.98e-17 | 0 | 2.22e-16 | 2.22e-16 | 2.22e-16 | 0 | 2.93e-12 | no | -9.94e-20 | 3.59e-21 | 6.14e-15 |
| 470 | first after 75% | symmetry-equivalent sites (tied score) | (1, 0, 0, -1) | (1, 0, 0, 0) | 5.19e-16 | 5.19e-16 | 0 | 2.22e-16 | 2.22e-16 | -2.22e-16 | -4.44e-16 | 2.1e-12 | no | 1.3e-19 | 4.88e-15 | 5.27e-15 |

Other pairs of distinct, equal-cost candidates from the same state (the quartiles of the eta=0 ranking at the first divergent state were fixed before computing energies):

| k | pair | labels a | labels b | parent a | parent b | ΔE_b−ΔE_a main | tight | change | threshold | resolved |
|---|---|---|---|---|---|---|---|---|---|---|
| 1 | q25_rank118-eta0 | eta0 | q25_rank118 | (-2, -2, 1, -2) | (2, -7, -2, -1) | 0 | 0 | 0 | 4.27e-12 | no |
| 1 | q50_rank237-eta0 | eta0 | q50_rank237 | (-2, -2, 1, -2) | (2, -6, 1, 0) | -2.22e-16 | -2.22e-16 | 0 | 4.27e-12 | no |
| 1 | q75_rank356-eta0 | eta0 | q75_rank356 | (-2, -2, 1, -2) | (2, -5, 1, 0) | 0 | -2.22e-16 | -2.22e-16 | 4.27e-12 | no |
| 1 | q100_rank474-eta0 | eta0 | q100_rank474 | (-2, -2, 1, -2) | (1, -2, -2, -2) | -2.22e-16 | 0 | 2.22e-16 | 4.27e-12 | no |
| 1 | q25_rank118-eta1 | eta1 | q25_rank118 | (-2, -2, -2, 1) | (2, -7, -2, -1) | 0 | 0 | 0 | 4.27e-12 | no |
| 1 | q50_rank237-eta1 | eta1 | q50_rank237 | (-2, -2, -2, 1) | (2, -6, 1, 0) | -2.22e-16 | -2.22e-16 | 0 | 4.27e-12 | no |
| 1 | q75_rank356-eta1 | eta1 | q75_rank356 | (-2, -2, -2, 1) | (2, -5, 1, 0) | 0 | -2.22e-16 | -2.22e-16 | 4.27e-12 | no |
| 1 | q100_rank474-eta1 | eta1 | q100_rank474 | (-2, -2, -2, 1) | (1, -2, -2, -2) | -2.22e-16 | 0 | 2.22e-16 | 4.27e-12 | no |
| 1 | q50_rank237-q25_rank118 | q25_rank118 | q50_rank237 | (2, -7, -2, -1) | (2, -6, 1, 0) | -2.22e-16 | -2.22e-16 | 0 | 4.27e-12 | no |
| 1 | q75_rank356-q25_rank118 | q25_rank118 | q75_rank356 | (2, -7, -2, -1) | (2, -5, 1, 0) | 0 | -2.22e-16 | -2.22e-16 | 4.27e-12 | no |
| 1 | q100_rank474-q25_rank118 | q25_rank118 | q100_rank474 | (2, -7, -2, -1) | (1, -2, -2, -2) | -2.22e-16 | 0 | 2.22e-16 | 4.27e-12 | no |
| 1 | q75_rank356-q50_rank237 | q50_rank237 | q75_rank356 | (2, -6, 1, 0) | (2, -5, 1, 0) | 2.22e-16 | 0 | -2.22e-16 | 4.27e-12 | no |
| 1 | q100_rank474-q50_rank237 | q50_rank237 | q100_rank474 | (2, -6, 1, 0) | (1, -2, -2, -2) | 0 | 2.22e-16 | 2.22e-16 | 4.27e-12 | no |
| 1 | q100_rank474-q75_rank356 | q75_rank356 | q100_rank474 | (2, -5, 1, 0) | (1, -2, -2, -2) | -2.22e-16 | 2.22e-16 | 4.44e-16 | 4.27e-12 | no |

Criterion: a paired difference is resolved only if |Δ| > 3·max(|change on tightening Poisson|, roundoff estimate ε·|E|·√n).
