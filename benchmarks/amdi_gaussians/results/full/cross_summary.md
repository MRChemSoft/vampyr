# Two Gaussians: cross-geometry summary

**Run notes** (`run_notes.txt`): Full run executed alone on the machine (Intel i5-8257U, 4 cores, OMP_NUM_THREADS=4).

Run directory `full`; configuration identical for G0, G1, G2, G3 (final re-timing: 5 interleaved repeats after 1 warm-up; Poisson eps 1e-06; projection 1e-07).
Environment per geometry: G0: commit d4be4b9 (dirty), OMP 4 (run_metadata.json); G1: commit d4be4b9 (dirty), OMP 4 (run_metadata.json); G2: commit d4be4b9 (dirty), OMP 4 (run_metadata.json); G3: commit d4be4b9 (dirty), OMP 4 (run_metadata.json).

Equal-size levels are node counts reached by native crop. The primary observable is the RMS of V − V_ex on the 65 sampled segment points; equal RMS does not prove equal 3D fields. A segment-RMS difference counts as resolved when it exceeds 3× the pruning-induced segment-RMS floor of the geometry, estimated on the unpruned tree (Poisson/projection/box changes of the unpruned potential).

| geom | levels | AMDI≠native cells | AMDI better (resolved) | native better (resolved) | AMDI≠norm-only cells | AMDI vs norm-only RMS differs (resolved) | best AMDI/native RMS ratio (level) |
|---|---|---|---|---|---|---|---|
| G0 | 15 | 9 | 2 | 0 | 1 | 0 | 0.170 (296 nodes) |
| G1 | 17 | 14 | 3 | 0 | 0 | 0 | 0.315 (40 nodes) |
| G2 | 16 | 9 | 2 | 0 | 2 | 0 | 0.085 (136 nodes) |
| G3 | 17 | 15 | 6 | 0 | 0 | 0 | 0.052 (224 nodes) |

Over the 4 curves: 13 of 65 levels resolved in favour of the collapse, 0 in favour of native crop. The levels are measured points along error-vs-size curves (each including the unpruned and the 8-root levels), not independent replicates.

Budgets (per method, the fastest candidate within the budget selected in the sweep, then re-timed; median of 5 interleaved repeats):

| geom | budget | native: \|ΔE\|, t | AMDI η=1: \|ΔE\|, t | norm-only: \|ΔE\|, t | t_nat/t_AMDI | equal error (ratio ≤ 1.10) | same tree |
|---|---|---|---|---|---|---|---|
| G0 | 0.001 | 2.11e-07, 3.86 s | 1.63e-07, 4.06 s | 2.11e-07, 4.13 s | 0.952 | no | [['native', 'normonly']] |
| G0 | 0.0001 | 2.11e-07, 3.86 s | 1.63e-07, 4.06 s | 2.11e-07, 4.13 s | 0.952 | no | [['native', 'normonly']] |
| G0 | 1e-05 | 2.11e-07, 3.86 s | 1.63e-07, 4.06 s | 2.11e-07, 4.13 s | 0.952 | no | [['native', 'normonly']] |
| G1 | 0.001 | 8.04e-07, 7.31 s | 2.66e-07, 7.05 s | 1.02e-08, 7.31 s | 1.036 | no | [] |
| G1 | 0.0001 | 8.04e-07, 7.31 s | 2.66e-07, 7.05 s | 1.02e-08, 7.31 s | 1.036 | no | [] |
| G1 | 1e-05 | 8.04e-07, 7.31 s | 2.66e-07, 7.05 s | 1.02e-08, 7.31 s | 1.036 | no | [] |
| G2 | 0.001 | 1.57e-07, 5.58 s | 6.38e-07, 5.91 s | 6.38e-07, 6.04 s | 0.944 | no | [['amdi', 'normonly']] |
| G2 | 0.0001 | 1.57e-07, 5.58 s | 6.38e-07, 5.91 s | 6.38e-07, 6.04 s | 0.944 | no | [['amdi', 'normonly']] |
| G2 | 1e-05 | 1.57e-07, 5.58 s | 6.38e-07, 5.91 s | 6.38e-07, 6.04 s | 0.944 | no | [['amdi', 'normonly']] |
| G3 | 0.001 | 1.1e-05, 5.07 s | 4.63e-07, 4.90 s | 1.32e-07, 4.90 s | 1.034 | no | [] |
| G3 | 0.0001 | 1.1e-05, 5.07 s | 4.63e-07, 4.90 s | 1.32e-07, 4.90 s | 1.034 | no | [] |
| G3 | 1e-05 | 9.98e-09, 5.13 s | 4.63e-07, 4.90 s | 1.32e-07, 4.90 s | 1.046 | no | [] |

Methods for which every budget selects the same candidate: G0 native crop, G0 AMDI η=1, G0 norm-only η=0, G1 native crop, G1 AMDI η=1, G1 norm-only η=0, G2 native crop, G2 AMDI η=1, G2 norm-only η=0, G3 AMDI η=1, G3 norm-only η=0.

Matched pairs (equal error: ratio ≤ 1.10, both above the energy floor; t = median [min, max] of 5 interleaved re-timings):

| geom | budget | arm | native param → arm param | nodes nat / arm | \|ΔE\| nat / arm | err ratio | min err / floor | same tree | t_nat (s) | t_arm (s) | t_nat/t_arm | ranges overlap |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| G0 | 0.001 | AMDI η=1 | 0.00464 → 596 | 200 / 200 | 2.11e-07 / 2.11e-07 | 1.000 | 44.59 | yes | 3.86 [3.77, 3.93] | 4.03 [4.02, 4.04] | 0.958 | no |
| G0 | 0.001 | norm-only η=0 | 0.00464 → 596 | 200 / 200 | 2.11e-07 / 2.11e-07 | 1.000 | 44.59 | yes | 3.86 [3.77, 3.93] | 4.13 [4.02, 4.23] | 0.936 | no |
| G0 | 0.0001 | AMDI η=1 | 0.00464 → 596 | 200 / 200 | 2.11e-07 / 2.11e-07 | 1.000 | 44.59 | yes | 3.86 [3.77, 3.93] | 4.03 [4.02, 4.04] | 0.958 | no |
| G0 | 0.0001 | norm-only η=0 | 0.00464 → 596 | 200 / 200 | 2.11e-07 / 2.11e-07 | 1.000 | 44.59 | yes | 3.86 [3.77, 3.93] | 4.13 [4.02, 4.23] | 0.936 | no |
| G0 | 1e-05 | AMDI η=1 | 0.00464 → 596 | 200 / 200 | 2.11e-07 / 2.11e-07 | 1.000 | 44.59 | yes | 3.86 [3.77, 3.93] | 4.03 [4.02, 4.04] | 0.958 | no |
| G0 | 1e-05 | norm-only η=0 | 0.00464 → 596 | 200 / 200 | 2.11e-07 / 2.11e-07 | 1.000 | 44.59 | yes | 3.86 [3.77, 3.93] | 4.13 [4.02, 4.23] | 0.936 | no |
| G1 | 0.001 | AMDI η=1 | 0.00215 → 583 | 256 / 264 | 3.04e-09 / 3.21e-09 | 1.058 | 1.04 | no | 7.40 [7.23, 7.72] | 7.98 [7.77, 8.17] | 0.927 | no |
| G1 | 0.001 | norm-only η=0 | 0.00215 → 583 | 256 / 264 | 3.04e-09 / 3.21e-09 | 1.058 | 1.04 | no | 7.40 [7.23, 7.72] | 8.11 [7.72, 8.27] | 0.912 | yes |
| G1 | 0.0001 | AMDI η=1 | 0.00215 → 583 | 256 / 264 | 3.04e-09 / 3.21e-09 | 1.058 | 1.04 | no | 7.40 [7.23, 7.72] | 7.98 [7.77, 8.17] | 0.927 | no |
| G1 | 0.0001 | norm-only η=0 | 0.00215 → 583 | 256 / 264 | 3.04e-09 / 3.21e-09 | 1.058 | 1.04 | no | 7.40 [7.23, 7.72] | 8.11 [7.72, 8.27] | 0.912 | yes |
| G1 | 1e-05 | AMDI η=1 | 0.00215 → 583 | 256 / 264 | 3.04e-09 / 3.21e-09 | 1.058 | 1.04 | no | 7.40 [7.23, 7.72] | 7.98 [7.77, 8.17] | 0.927 | no |
| G1 | 1e-05 | norm-only η=0 | 0.00215 → 583 | 256 / 264 | 3.04e-09 / 3.21e-09 | 1.058 | 1.04 | no | 7.40 [7.23, 7.72] | 8.11 [7.72, 8.27] | 0.912 | yes |
| G2 | 0.001 | AMDI η=1 | 0.01 → 632 | 168 / 168 | 3.78e-05 / 3.78e-05 | 1.000 | 4274.27 | yes | 7.13 [4.39, 9.04] | 7.58 [4.61, 10.79] | 0.941 | yes |
| G2 | 0.001 | norm-only η=0 | 0.01 → 632 | 168 / 168 | 3.78e-05 / 3.78e-05 | 1.000 | 4274.27 | yes | 7.13 [4.39, 9.04] | 7.67 [4.63, 8.72] | 0.930 | yes |
| G2 | 0.0001 | AMDI η=1 | 0.01 → 632 | 168 / 168 | 3.78e-05 / 3.78e-05 | 1.000 | 4274.27 | yes | 7.13 [4.39, 9.04] | 7.58 [4.61, 10.79] | 0.941 | yes |
| G2 | 0.0001 | norm-only η=0 | 0.01 → 632 | 168 / 168 | 3.78e-05 / 3.78e-05 | 1.000 | 4274.27 | yes | 7.13 [4.39, 9.04] | 7.67 [4.63, 8.72] | 0.930 | yes |
| G2 | 1e-05 | AMDI η=1 | 0.00464 → 624 | 232 / 232 | 1.57e-07 / 1.57e-07 | 1.000 | 17.75 | yes | 5.58 [3.52, 6.21] | 3.66 [3.53, 6.21] | 1.523 | yes |
| G2 | 1e-05 | norm-only η=0 | 0.00464 → 624 | 232 / 232 | 1.57e-07 / 1.57e-07 | 1.000 | 17.75 | yes | 5.58 [3.52, 6.21] | 4.25 [3.62, 6.27] | 1.314 | yes |
| G3 | 0.001 | AMDI η=1 | 0.00464 → 646 | 120 / 96 | 0.000182 / 0.000198 | 1.090 | 75056.80 | no | 5.58 [5.47, 5.88] | 6.06 [5.77, 6.65] | 0.921 | yes |
| G3 | 0.001 | norm-only η=0 | 0.00464 → 646 | 120 / 96 | 0.000182 / 0.000198 | 1.090 | 75056.80 | no | 5.58 [5.47, 5.88] | 6.09 [5.87, 6.55] | 0.915 | yes |
| G3 | 0.0001 | AMDI η=1 | 0.00215 → 643 | 176 / 120 | 9.18e-05 / 9.58e-05 | 1.043 | 37958.91 | no | 5.57 [5.44, 5.60] | 5.52 [5.38, 5.58] | 1.009 | yes |
| G3 | 0.0001 | norm-only η=0 | 0.00215 → 643 | 176 / 120 | 9.18e-05 / 9.58e-05 | 1.043 | 37958.91 | no | 5.57 [5.44, 5.60] | 5.36 [5.33, 5.82] | 1.039 | yes |
| G3 | 1e-05 | AMDI η=1 | 4.64e-05 → 614 | 464 / 352 | 2.45e-09 / 2.46e-09 | 1.004 | 1.01 | no | 5.62 [5.57, 5.80] | 5.70 [5.59, 5.81] | 0.986 | yes |
| G3 | 1e-05 | norm-only η=0 | 4.64e-05 → 614 | 464 / 352 | 2.45e-09 / 2.46e-09 | 1.004 | 1.01 | no | 5.62 [5.57, 5.80] | 5.56 [5.54, 5.64] | 1.010 | yes |

Same-tree matched pairs (both selectors reach the same cells, so t_nat/t_arm measures only the selection overhead and timing noise): G0 0.001 AMDI η=1 (0.96), G0 0.001 norm-only η=0 (0.94), G0 0.0001 AMDI η=1 (0.96), G0 0.0001 norm-only η=0 (0.94), G0 1e-05 AMDI η=1 (0.96), G0 1e-05 norm-only η=0 (0.94), G2 0.001 AMDI η=1 (0.94), G2 0.001 norm-only η=0 (0.93), G2 0.0001 AMDI η=1 (0.94), G2 0.0001 norm-only η=0 (0.93), G2 1e-05 AMDI η=1 (1.52), G2 1e-05 norm-only η=0 (1.31).
Distinct-tree matched pairs (t_nat/t_arm): G1 0.001 AMDI η=1 (0.93), G1 0.001 norm-only η=0 (0.91), G1 0.0001 AMDI η=1 (0.93), G1 0.0001 norm-only η=0 (0.91), G1 1e-05 AMDI η=1 (0.93), G1 1e-05 norm-only η=0 (0.91), G3 0.001 AMDI η=1 (0.92), G3 0.001 norm-only η=0 (0.92), G3 0.0001 AMDI η=1 (1.01), G3 0.0001 norm-only η=0 (1.04), G3 1e-05 AMDI η=1 (0.99), G3 1e-05 norm-only η=0 (1.01).
Matched pairs whose smaller error is below 1.10× the energy floor (equal only within the numerical resolution): G1 0.001 AMDI η=1 (1.04), G1 0.001 norm-only η=0 (1.04), G1 0.0001 AMDI η=1 (1.04), G1 0.0001 norm-only η=0 (1.04), G1 1e-05 AMDI η=1 (1.04), G1 1e-05 norm-only η=0 (1.04), G3 1e-05 AMDI η=1 (1.01), G3 1e-05 norm-only η=0 (1.01).
Relative spread (max − min)/median of the re-timed configurations: G0 1–5 %; G1 3–8 %; G2 46–108 %; G3 2–14 %.
