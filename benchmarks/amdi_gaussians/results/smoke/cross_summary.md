# Two Gaussians: cross-geometry summary

**Run notes** (`run_notes.txt`): Smoke run executed while the phase-1 helium diagnostics were running on the same machine: its timings are not usable for timing comparisons (accuracy columns are unaffected).

Run directory `smoke`; configuration identical for G0, G1, G2, G3 (final re-timing: 2 interleaved repeats after 1 warm-up; Poisson eps 1e-05; projection 1e-05).
Environment per geometry: G0: commit d4be4b9 (dirty), OMP 2 (run_metadata.json); G1: commit d4be4b9 (dirty), OMP 2 (run_metadata.json); G2: commit d4be4b9 (dirty), OMP 2 (run_metadata.json); G3: commit d4be4b9 (dirty), OMP 2 (run_metadata.json).

Equal-size levels are node counts reached by native crop. The primary observable is the RMS of V − V_ex on the 65 sampled segment points; equal RMS does not prove equal 3D fields. A segment-RMS difference counts as resolved when it exceeds 3× the pruning-induced segment-RMS floor of the geometry, estimated on the unpruned tree (Poisson/projection/box changes of the unpruned potential).

| geom | levels | AMDI≠native cells | AMDI better (resolved) | native better (resolved) | AMDI≠norm-only cells | AMDI vs norm-only RMS differs (resolved) | best AMDI/native RMS ratio (level) |
|---|---|---|---|---|---|---|---|
| G0 | 6 | 4 | 1 | 0 | 1 | 0 | 0.357 (296 nodes) |
| G1 | 6 | 3 | 1 | 0 | 1 | 0 | 0.528 (112 nodes) |
| G2 | 6 | 2 | 0 | 0 | 1 | 0 | 1.000 (776 nodes) |
| G3 | 7 | 5 | 3 | 0 | 0 | 0 | 0.052 (224 nodes) |

Over the 4 curves: 5 of 25 levels resolved in favour of the collapse, 0 in favour of native crop. The levels are measured points along error-vs-size curves (each including the unpruned and the 8-root levels), not independent replicates.

Budgets (per method, the fastest candidate within the budget selected in the sweep, then re-timed; median of 2 interleaved repeats):

| geom | budget | native: \|ΔE\|, t | AMDI η=1: \|ΔE\|, t | norm-only: \|ΔE\|, t | t_nat/t_AMDI | equal error (ratio ≤ 1.10) | same tree |
|---|---|---|---|---|---|---|---|
| G0 | 0.001 | 3.15e-08, 3.55 s | 8.39e-05, 3.00 s | 2.47e-07, 3.08 s | 1.180 | no | [] |
| G0 | 0.0001 | 3.15e-08, 3.55 s | 8.39e-05, 3.00 s | 2.47e-07, 3.08 s | 1.180 | no | [] |
| G0 | 1e-05 | 3.15e-08, 3.55 s | 3.22e-08, 3.39 s | 2.47e-07, 3.08 s | 1.047 | yes | [] |
| G1 | 0.001 | 4.38e-08, 3.21 s | 3.06e-05, 3.40 s | 3.06e-05, 3.60 s | 0.944 | no | [['amdi', 'normonly']] |
| G1 | 0.0001 | 4.38e-08, 3.21 s | 3.06e-05, 3.40 s | 3.06e-05, 3.60 s | 0.944 | no | [['amdi', 'normonly']] |
| G1 | 1e-05 | 4.38e-08, 3.21 s | 1.07e-06, 3.06 s | 1.07e-06, 3.74 s | 1.051 | no | [['amdi', 'normonly']] |
| G2 | 0.001 | 3.79e-05, 6.04 s | 4.14e-08, 3.32 s | 4.5e-05, 2.59 s | 1.818 | no | [] |
| G2 | 0.0001 | 3.79e-05, 6.04 s | 4.14e-08, 3.32 s | 4.5e-05, 2.59 s | 1.818 | no | [] |
| G2 | 1e-05 | 4.14e-08, 3.66 s | 4.14e-08, 3.32 s | 4.14e-08, 8.77 s | 1.103 | yes | [['native', 'normonly']] |
| G3 | 0.001 | 1.11e-05, 2.76 s | 1.67e-05, 2.73 s | 1.67e-05, 3.32 s | 1.012 | no | [['amdi', 'normonly']] |
| G3 | 0.0001 | 1.11e-05, 2.76 s | 1.67e-05, 2.73 s | 1.67e-05, 3.32 s | 1.012 | no | [['amdi', 'normonly']] |
| G3 | 1e-05 | 3.41e-08, 2.10 s | 4.92e-07, 2.44 s | 3.65e-08, 3.79 s | 0.861 | no | [] |

Methods for which every budget selects the same candidate: G0 native crop, G0 norm-only η=0, G1 native crop, G2 AMDI η=1.

Matched pairs (equal error: ratio ≤ 1.10, both above the energy floor; t = median [min, max] of 2 interleaved re-timings):

| geom | budget | arm | native param → arm param | nodes nat / arm | \|ΔE\| nat / arm | err ratio | min err / floor | same tree | t_nat (s) | t_arm (s) | t_nat/t_arm | ranges overlap |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| G0 | 0.001 | AMDI η=1 | 0.001 → 132 | 296 / 296 | 3.2e-08 / 3.22e-08 | 1.005 | 1.02 | no | 3.28 [3.22, 3.35] | 3.39 [3.30, 3.47] | 0.969 | yes |
| G0 | 0.001 | norm-only η=0 | 0.001 → 132 | 296 / 296 | 3.2e-08 / 3.22e-08 | 1.005 | 1.02 | no | 3.28 [3.22, 3.35] | 3.30 [3.24, 3.36] | 0.993 | yes |
| G0 | 0.0001 | AMDI η=1 | 0.001 → 132 | 296 / 296 | 3.2e-08 / 3.22e-08 | 1.005 | 1.02 | no | 3.28 [3.22, 3.35] | 3.39 [3.30, 3.47] | 0.969 | yes |
| G0 | 0.0001 | norm-only η=0 | 0.001 → 132 | 296 / 296 | 3.2e-08 / 3.22e-08 | 1.005 | 1.02 | no | 3.28 [3.22, 3.35] | 3.30 [3.24, 3.36] | 0.993 | yes |
| G0 | 1e-05 | AMDI η=1 | 0.001 → 132 | 296 / 296 | 3.2e-08 / 3.22e-08 | 1.005 | 1.02 | no | 3.28 [3.22, 3.35] | 3.39 [3.30, 3.47] | 0.969 | yes |
| G0 | 1e-05 | norm-only η=0 | 0.001 → 132 | 296 / 296 | 3.2e-08 / 3.22e-08 | 1.005 | 1.02 | no | 3.28 [3.22, 3.35] | 3.30 [3.24, 3.36] | 0.993 | yes |
| G1 | 0.001 | AMDI η=1 | 0.0001 → 36 | 400 / 872 | 4.39e-08 / 4.39e-08 | 1.000 | 1.00 | no | 3.34 [2.60, 4.08] | 4.10 [3.35, 4.84] | 0.816 | yes |
| G1 | 0.001 | norm-only η=0 | 0.0001 → 36 | 400 / 872 | 4.39e-08 / 4.39e-08 | 1.000 | 1.00 | no | 3.34 [2.60, 4.08] | 4.84 [4.76, 4.91] | 0.691 | no |
| G1 | 0.0001 | AMDI η=1 | 0.0001 → 36 | 400 / 872 | 4.39e-08 / 4.39e-08 | 1.000 | 1.00 | no | 3.34 [2.60, 4.08] | 4.10 [3.35, 4.84] | 0.816 | yes |
| G1 | 0.0001 | norm-only η=0 | 0.0001 → 36 | 400 / 872 | 4.39e-08 / 4.39e-08 | 1.000 | 1.00 | no | 3.34 [2.60, 4.08] | 4.84 [4.76, 4.91] | 0.691 | no |
| G1 | 1e-05 | AMDI η=1 | 0.0001 → 36 | 400 / 872 | 4.39e-08 / 4.39e-08 | 1.000 | 1.00 | no | 3.34 [2.60, 4.08] | 4.10 [3.35, 4.84] | 0.816 | yes |
| G1 | 1e-05 | norm-only η=0 | 0.0001 → 36 | 400 / 872 | 4.39e-08 / 4.39e-08 | 1.000 | 1.00 | no | 3.34 [2.60, 4.08] | 4.84 [4.76, 4.91] | 0.691 | no |
| G2 | 0.001 | AMDI η=1 | 0.01 → 152 | 168 / 168 | 3.79e-05 / 3.79e-05 | 1.000 | 914.45 | yes | 6.04 [2.70, 9.38] | 3.23 [2.69, 3.78] | 1.867 | yes |
| G2 | 0.001 | norm-only η=0 | 0.01 → 152 | 168 / 168 | 3.79e-05 / 3.79e-05 | 1.000 | 914.45 | yes | 6.04 [2.70, 9.38] | 2.67 [2.53, 2.80] | 2.265 | yes |
| G2 | 0.0001 | AMDI η=1 | 0.01 → 152 | 168 / 168 | 3.79e-05 / 3.79e-05 | 1.000 | 914.45 | yes | 6.04 [2.70, 9.38] | 3.23 [2.69, 3.78] | 1.867 | yes |
| G2 | 0.0001 | norm-only η=0 | 0.01 → 152 | 168 / 168 | 3.79e-05 / 3.79e-05 | 1.000 | 914.45 | yes | 6.04 [2.70, 9.38] | 2.67 [2.53, 2.80] | 2.265 | yes |
| G2 | 1e-05 | AMDI η=1 | 0.001 → 136 | 296 / 296 | 4.15e-08 / 4.15e-08 | 1.000 | 1.00 | yes | 2.90 [2.76, 3.05] | 5.62 [3.05, 8.20] | 0.516 | no |
| G2 | 1e-05 | norm-only η=0 | 0.001 → 136 | 296 / 296 | 4.15e-08 / 4.15e-08 | 1.000 | 1.00 | yes | 2.90 [2.76, 3.05] | 6.97 [2.94, 11.01] | 0.417 | yes |
| G3 | 0.001 | AMDI η=1 | 0.0001 → 114 | 400 / 288 | 3.41e-08 / 3.42e-08 | 1.001 | 1.00 | no | 2.10 [2.08, 2.12] | 2.20 [2.13, 2.27] | 0.957 | no |
| G3 | 0.001 | norm-only η=0 | 0.0001 → 114 | 400 / 288 | 3.41e-08 / 3.42e-08 | 1.001 | 1.00 | no | 2.10 [2.08, 2.12] | 2.18 [2.05, 2.31] | 0.967 | yes |
| G3 | 0.0001 | AMDI η=1 | 0.0001 → 114 | 400 / 288 | 3.41e-08 / 3.42e-08 | 1.001 | 1.00 | no | 2.10 [2.08, 2.12] | 2.20 [2.13, 2.27] | 0.957 | no |
| G3 | 0.0001 | norm-only η=0 | 0.0001 → 114 | 400 / 288 | 3.41e-08 / 3.42e-08 | 1.001 | 1.00 | no | 2.10 [2.08, 2.12] | 2.18 [2.05, 2.31] | 0.967 | yes |
| G3 | 1e-05 | AMDI η=1 | 0.0001 → 114 | 400 / 288 | 3.41e-08 / 3.42e-08 | 1.001 | 1.00 | no | 2.10 [2.08, 2.12] | 2.20 [2.13, 2.27] | 0.957 | no |
| G3 | 1e-05 | norm-only η=0 | 0.0001 → 114 | 400 / 288 | 3.41e-08 / 3.42e-08 | 1.001 | 1.00 | no | 2.10 [2.08, 2.12] | 2.18 [2.05, 2.31] | 0.967 | yes |

Same-tree matched pairs (both selectors reach the same cells, so t_nat/t_arm measures only the selection overhead and timing noise): G2 0.001 AMDI η=1 (1.87), G2 0.001 norm-only η=0 (2.27), G2 0.0001 AMDI η=1 (1.87), G2 0.0001 norm-only η=0 (2.27), G2 1e-05 AMDI η=1 (0.52), G2 1e-05 norm-only η=0 (0.42).
Distinct-tree matched pairs (t_nat/t_arm): G0 0.001 AMDI η=1 (0.97), G0 0.001 norm-only η=0 (0.99), G0 0.0001 AMDI η=1 (0.97), G0 0.0001 norm-only η=0 (0.99), G0 1e-05 AMDI η=1 (0.97), G0 1e-05 norm-only η=0 (0.99), G1 0.001 AMDI η=1 (0.82), G1 0.001 norm-only η=0 (0.69), G1 0.0001 AMDI η=1 (0.82), G1 0.0001 norm-only η=0 (0.69), G1 1e-05 AMDI η=1 (0.82), G1 1e-05 norm-only η=0 (0.69), G3 0.001 AMDI η=1 (0.96), G3 0.001 norm-only η=0 (0.97), G3 0.0001 AMDI η=1 (0.96), G3 0.0001 norm-only η=0 (0.97), G3 1e-05 AMDI η=1 (0.96), G3 1e-05 norm-only η=0 (0.97).
Matched pairs whose smaller error is below 1.10× the energy floor (equal only within the numerical resolution): G0 0.001 AMDI η=1 (1.02), G0 0.001 norm-only η=0 (1.02), G0 0.0001 AMDI η=1 (1.02), G0 0.0001 norm-only η=0 (1.02), G0 1e-05 AMDI η=1 (1.02), G0 1e-05 norm-only η=0 (1.02), G1 0.001 AMDI η=1 (1.00), G1 0.001 norm-only η=0 (1.00), G1 0.0001 AMDI η=1 (1.00), G1 0.0001 norm-only η=0 (1.00), G1 1e-05 AMDI η=1 (1.00), G1 1e-05 norm-only η=0 (1.00), G2 1e-05 AMDI η=1 (1.00), G2 1e-05 norm-only η=0 (1.00), G3 0.001 AMDI η=1 (1.00), G3 0.001 norm-only η=0 (1.00), G3 0.0001 AMDI η=1 (1.00), G3 0.0001 norm-only η=0 (1.00), G3 1e-05 AMDI η=1 (1.00), G3 1e-05 norm-only η=0 (1.00).
Relative spread (max − min)/median of the re-timed configurations: G0 4–11 %; G1 1–48 %; G2 3–116 %; G3 2–61 %.
