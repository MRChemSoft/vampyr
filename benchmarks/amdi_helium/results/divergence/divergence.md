# First divergent collapse choices (frozen helium)

eta=0 path: 384 collapses, 257 states where eta=0 and eta=1 choose differently. Poisson main eps 1e-06, tight eps 1e-07.

| k | why | class | eta0 parent | eta1 parent | p2 eta0 | p2 eta1 | ΔE eta0 (main) | ΔE eta1 (main) | ΔE₁−ΔE₀ main | tight | change | threshold | resolved | identity ΔE₁−ΔE₀ | |ΔV| eta0 | |ΔV| eta1 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 0 | first | different decision | (4, -1, 0, -2) | (3, 1, -1, -1) | 4.46e-20 | 3.17e-18 | -4.44e-16 | -4.44e-16 | 0 | 0 | 0 | 4.45e-12 | no | -1.36e-19 | 5.79e-15 | 6.07e-15 |
| 1 | first | different decision | (4, 0, -2, -1) | (3, 1, -1, -1) | 4.46e-20 | 3.17e-18 | 4.44e-16 | 4.44e-16 | 0 | 0 | 0 | 4.45e-12 | no | -2.43e-19 | 4.29e-15 | 6.26e-15 |
| 2 | first | different decision | (4, -2, 0, 0) | (3, 1, -1, -1) | 4.46e-20 | 3.17e-18 | 0 | -8.88e-16 | -8.88e-16 | -4.44e-16 | 4.44e-16 | 4.44e-12 | no | -1.89e-19 | 5.85e-15 | 5.34e-15 |
| 96 | first after 25% | different decision | (2, -2, 1, -1) | (0, 1, 1, 0) | 4.22e-18 | 6.24e-17 | -4.44e-16 | -8.88e-16 | -4.44e-16 | 0 | 4.44e-16 | 3.86e-12 | no | 6.43e-19 | 5.29e-15 | 3.97e-15 |
| 193 | first after 50% | symmetry-equivalent sites (tied score) | (0, -2, 0, 1) | (0, 1, 1, -1) | 6.24e-17 | 6.24e-17 | 0 | 0 | 0 | 4.44e-16 | 4.44e-16 | 3.14e-12 | no | -3.77e-20 | 1.42e-15 | 7.55e-16 |
| 288 | first after 75% | symmetry-equivalent sites (tied score) | (-1, 0, -1, 1) | (-1, -1, -2, 0) | 2.18e-14 | 2.18e-14 | 0 | 4.44e-16 | 4.44e-16 | -8.88e-16 | -1.33e-15 | 2.23e-12 | no | 1.17e-20 | 7.07e-16 | 8.62e-16 |

Distinct candidates of the same list at the first divergent state (quartiles of the eta=0 ranking, fixed before computing energies):

| pair | parent a | parent b | ΔE_b−ΔE_a main | tight | change | threshold | resolved |
|---|---|---|---|---|---|---|---|
| q25_rank66-eta0 | (4, -1, 0, -2) | (5, 0, -1, 0) | 0 | 4.44e-16 | 4.44e-16 | 4.45e-12 | no |
| q50_rank132-eta0 | (4, -1, 0, -2) | (1, -3, 0, 0) | 4.44e-16 | -4.44e-16 | -8.88e-16 | 4.45e-12 | no |
| q75_rank197-eta0 | (4, -1, 0, -2) | (0, -2, 1, -1) | 4.44e-16 | 0 | -4.44e-16 | 4.45e-12 | no |
| q100_rank263-eta0 | (4, -1, 0, -2) | (1, -2, 0, -1) | 0 | 0 | 0 | 4.45e-12 | no |

Criterion: a paired difference is resolved only if |Δ| > 3·max(|change on tightening Poisson|, roundoff estimate ε·|E|·√n).

## Identity with compatible grids (V_T on T's grid, K d on d's grid)

| k | pair | parent a | parent b | ΔE₍b₎−ΔE₍a₎ main | tight | change | threshold | resolved |
|---|---|---|---|---|---|---|---|---|
| 0 | eta1-eta0 | (4, -1, 0, -2) | (3, 1, -1, -1) | -4.3e-18 | -4.32e-18 | -2.3e-20 | 6.9e-20 | yes |
| 0 | q25_rank66-eta0 | (4, -1, 0, -2) | (5, 0, -1, 0) | 9.28e-19 | 9.26e-19 | -1.1e-21 | 3.3e-21 | yes |
| 0 | q50_rank132-eta0 | (4, -1, 0, -2) | (1, -3, 0, 0) | 5.32e-17 | 3.33e-17 | -2e-17 | 6e-17 | no |
| 0 | q75_rank197-eta0 | (4, -1, 0, -2) | (0, -2, 1, -1) | -8.53e-16 | -8.31e-16 | 2.2e-17 | 6.6e-17 | yes |
| 0 | q100_rank263-eta0 | (4, -1, 0, -2) | (1, -2, 0, -1) | -8.77e-15 | -8.71e-15 | 5.7e-17 | 1.7e-16 | yes |

| k | alternative | parent | lin main | quad main | lin tight | quad tight |
|---|---|---|---|---|---|---|
| 0 | eta0 | (4, -1, 0, -2) | -1.23e-18 | 1.06e-23 | -1.22e-18 | 1.06e-23 |
| 0 | eta1 | (3, 1, -1, -1) | -5.53e-18 | 3.24e-21 | -5.55e-18 | 3.24e-21 |
| 0 | q25_rank66 | (5, 0, -1, 0) | -2.98e-19 | 1.06e-22 | -2.98e-19 | 1.06e-22 |
| 0 | q50_rank132 | (1, -3, 0, 0) | 5.18e-17 | 1.24e-19 | 3.2e-17 | 1.24e-19 |
| 0 | q75_rank197 | (0, -2, 1, -1) | -8.58e-16 | 3.76e-18 | -8.36e-16 | 3.76e-18 |
| 0 | q100_rank263 | (1, -2, 0, -1) | -8.8e-15 | 2.88e-17 | -8.74e-15 | 2.88e-17 |
