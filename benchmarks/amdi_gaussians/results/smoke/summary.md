# Two Gaussians: summary over geometries

**Run notes** (`run_notes.txt`): Smoke run executed while the phase-1 helium diagnostics were running on the same machine: its timings are not usable for timing comparisons (accuracy columns are unaffected).

Per-geometry tables (`G*/tables.md`, regenerated from the CSVs). Budget rows show, for each method, the fastest candidate within the budget selected in the sweep (one timing) and then re-timed (2 interleaved repeats): those candidates are not at equal error. Matched pairs are the equal-error comparison; same-tree flags, error ratios and timing dispersion are in `cross_summary.md`.

## G0: D = 2 bohr, u = (1.0000, 0.0000, 0.0000)

Unpruned: 1352 nodes, N−2 = +1.7e-12, E = 1.550306101685, E_ex = 1.550306133181, E−E_ex = -3.15e-08 Ha, RMS(V−V_ex) on segment = 2.82e-06.
Resolution: |E−E_ex| floor 3.1e-08 Ha (pruning-induced floor 3.0e-08); segment RMS floor 2.8e-06 (pruning-induced 2.8e-06); supported budgets [0.001, 0.0001, 1e-05].

## Equal size (node counts reached by native crop)

| nodes | coefs | native crop RMS(V−V_ex) | AMDI η=1 RMS(V−V_ex) | norm-only η=0 RMS(V−V_ex) | native crop \|ΔE\| | AMDI η=1 \|ΔE\| | norm-only η=0 \|ΔE\| | AMDI η=1 = native cells | norm-only η=0 = native cells |
|---|---|---|---|---|---|---|---|---|---|
| 1352 | 2045952 | 2.82e-06 | 2.82e-06 | 2.82e-06 | 3.15e-08 | 3.15e-08 | 3.15e-08 | yes | yes |
| 680 | 1029888 | 2.82e-06 | 2.82e-06 | 2.82e-06 | 3.15e-08 | 3.15e-08 | 3.15e-08 | no (256) | no (192) |
| 360 | 546048 | 2.82e-06 | 2.82e-06 | 2.82e-06 | 3.15e-08 | 3.15e-08 | 3.15e-08 | no (64) | no (64) |
| 296 | 449280 | 7.88e-06 | 2.82e-06 | 2.82e-06 | 3.2e-08 | 3.22e-08 | 3.22e-08 | no (64) | no (64) |
| 136 | 207360 | 0.00208 | 0.000919 | 0.000919 | 0.00223 | 8.39e-05 | 8.39e-05 | no (64) | no (64) |
| 8 | 13824 | 0.144 | 0.144 | 0.144 | 0.0352 | 0.0352 | 0.0352 | yes | yes |

## Budgets (fastest valid candidate selected in the sweep, then re-timed: median of 2 interleaved repeats)

| budget | native crop (param, \|ΔE\|, t s, V nodes) | AMDI η=1 (param, \|ΔE\|, t s, V nodes) | norm-only η=0 (param, \|ΔE\|, t s, V nodes) | same tree | matched pairs (ratio, t_nat/t_m) |
|---|---|---|---|---|---|
| 0.001 | 0.0001, 3.15e-08, 3.55, 328 | 152, 8.39e-05, 3.00, 328 | 144, 2.47e-07, 3.08, 328 | [] | amdi: 1.005, 0.969; normonly: 1.005, 0.993 |
| 0.0001 | 0.0001, 3.15e-08, 3.55, 328 | 152, 8.39e-05, 3.00, 328 | 144, 2.47e-07, 3.08, 328 | [] | amdi: 1.005, 0.969; normonly: 1.005, 0.993 |
| 1e-05 | 0.0001, 3.15e-08, 3.55, 328 | 132, 3.22e-08, 3.39, 328 | 144, 2.47e-07, 3.08, 328 | [] | amdi: 1.005, 0.969; normonly: 1.005, 0.993 |


## G1: D = 2 bohr, u = (0.2673, 0.5345, 0.8018)

Unpruned: 1160 nodes, N−2 = -6.9e-11, E = 1.550306089254, E_ex = 1.550306133181, E−E_ex = -4.39e-08 Ha, RMS(V−V_ex) on segment = 2.06e-06.
Resolution: |E−E_ex| floor 4.4e-08 Ha (pruning-induced floor 4.1e-08); segment RMS floor 2.1e-06 (pruning-induced 1.7e-06); supported budgets [0.001, 0.0001, 1e-05].

## Equal size (node counts reached by native crop)

| nodes | coefs | native crop RMS(V−V_ex) | AMDI η=1 RMS(V−V_ex) | norm-only η=0 RMS(V−V_ex) | native crop \|ΔE\| | AMDI η=1 \|ΔE\| | norm-only η=0 \|ΔE\| | AMDI η=1 = native cells | norm-only η=0 = native cells |
|---|---|---|---|---|---|---|---|---|---|
| 1160 | 1755648 | 2.06e-06 | 2.06e-06 | 2.06e-06 | 4.39e-08 | 4.39e-08 | 4.39e-08 | yes | yes |
| 656 | 993600 | 2.06e-06 | 2.06e-06 | 2.06e-06 | 4.39e-08 | 4.39e-08 | 4.39e-08 | no (128) | no (128) |
| 400 | 606528 | 2.06e-06 | 2.06e-06 | 2.06e-06 | 4.39e-08 | 4.39e-08 | 4.39e-08 | no (32) | no (32) |
| 280 | 425088 | 2.1e-06 | 2.1e-06 | 2.1e-06 | 4.38e-08 | 4.38e-08 | 4.38e-08 | yes | yes |
| 112 | 171072 | 0.00292 | 0.00154 | 0.00154 | 0.00255 | 0.000725 | 0.000725 | no (64) | no (64) |
| 8 | 13824 | 0.174 | 0.174 | 0.174 | 0.14 | 0.14 | 0.14 | yes | yes |

## Budgets (fastest valid candidate selected in the sweep, then re-timed: median of 2 interleaved repeats)

| budget | native crop (param, \|ΔE\|, t s, V nodes) | AMDI η=1 (param, \|ΔE\|, t s, V nodes) | norm-only η=0 (param, \|ΔE\|, t s, V nodes) | same tree | matched pairs (ratio, t_nat/t_m) |
|---|---|---|---|---|---|
| 0.001 | 0.001, 4.38e-08, 3.21, 296 | 125, 3.06e-05, 3.40, 296 | 125, 3.06e-05, 3.60, 296 | [['amdi', 'normonly']] | amdi: 1.000, 0.816; normonly: 1.000, 0.691 |
| 0.0001 | 0.001, 4.38e-08, 3.21, 296 | 125, 3.06e-05, 3.40, 296 | 125, 3.06e-05, 3.60, 296 | [['amdi', 'normonly']] | amdi: 1.000, 0.816; normonly: 1.000, 0.691 |
| 1e-05 | 0.001, 4.38e-08, 3.21, 296 | 121, 1.07e-06, 3.06, 296 | 121, 1.07e-06, 3.74, 296 | [['amdi', 'normonly']] | amdi: 1.000, 0.816; normonly: 1.000, 0.691 |


## G2: D = 4 bohr, u = (1.0000, 0.0000, 0.0000)

Unpruned: 1384 nodes, N−2 = -2.0e-11, E = 1.329938700968, E_ex = 1.329938742365, E−E_ex = -4.14e-08 Ha, RMS(V−V_ex) on segment = 4.96e-06.
Resolution: |E−E_ex| floor 4.1e-08 Ha (pruning-induced floor 3.9e-08); segment RMS floor 5.0e-06 (pruning-induced 4.7e-06); supported budgets [0.001, 0.0001, 1e-05].

## Equal size (node counts reached by native crop)

| nodes | coefs | native crop RMS(V−V_ex) | AMDI η=1 RMS(V−V_ex) | norm-only η=0 RMS(V−V_ex) | native crop \|ΔE\| | AMDI η=1 \|ΔE\| | norm-only η=0 \|ΔE\| | AMDI η=1 = native cells | norm-only η=0 = native cells |
|---|---|---|---|---|---|---|---|---|---|
| 1384 | 2094336 | 4.96e-06 | 4.96e-06 | 4.96e-06 | 4.14e-08 | 4.14e-08 | 4.14e-08 | yes | yes |
| 776 | 1175040 | 4.96e-06 | 4.96e-06 | 4.96e-06 | 4.14e-08 | 4.14e-08 | 4.14e-08 | no (64) | yes |
| 424 | 642816 | 4.96e-06 | 4.96e-06 | 4.96e-06 | 4.14e-08 | 4.14e-08 | 4.14e-08 | no (64) | no (64) |
| 296 | 449280 | 4.96e-06 | 4.96e-06 | 4.96e-06 | 4.15e-08 | 4.15e-08 | 4.15e-08 | yes | yes |
| 168 | 255744 | 0.000758 | 0.000758 | 0.000758 | 3.79e-05 | 3.79e-05 | 3.79e-05 | yes | yes |
| 8 | 13824 | 0.135 | 0.135 | 0.135 | 0.126 | 0.126 | 0.126 | yes | yes |

## Budgets (fastest valid candidate selected in the sweep, then re-timed: median of 2 interleaved repeats)

| budget | native crop (param, \|ΔE\|, t s, V nodes) | AMDI η=1 (param, \|ΔE\|, t s, V nodes) | norm-only η=0 (param, \|ΔE\|, t s, V nodes) | same tree | matched pairs (ratio, t_nat/t_m) |
|---|---|---|---|---|---|
| 0.001 | 0.01, 3.79e-05, 6.04, 328 | 76, 4.14e-08, 3.32, 328 | 154, 4.5e-05, 2.59, 328 | [] | amdi: 1.000, 1.867; normonly: 1.000, 2.265 |
| 0.0001 | 0.01, 3.79e-05, 6.04, 328 | 76, 4.14e-08, 3.32, 328 | 154, 4.5e-05, 2.59, 328 | [] | amdi: 1.000, 1.867; normonly: 1.000, 2.265 |
| 1e-05 | 0, 4.14e-08, 3.66, 328 | 76, 4.14e-08, 3.32, 328 | 0, 4.14e-08, 8.77, 328 | [['native', 'normonly']] | amdi: 1.000, 0.516; normonly: 1.000, 0.417 |


## G3: D = 4 bohr, u = (0.2673, 0.5345, 0.8018)

Unpruned: 1200 nodes, N−2 = -3.0e-11, E = 1.329938708236, E_ex = 1.329938742365, E−E_ex = -3.41e-08 Ha, RMS(V−V_ex) on segment = 2.33e-07.
Resolution: |E−E_ex| floor 3.4e-08 Ha (pruning-induced floor 3.2e-08); segment RMS floor 2.3e-07 (pruning-induced 1.8e-07); supported budgets [0.001, 0.0001, 1e-05].

## Equal size (node counts reached by native crop)

| nodes | coefs | native crop RMS(V−V_ex) | AMDI η=1 RMS(V−V_ex) | norm-only η=0 RMS(V−V_ex) | native crop \|ΔE\| | AMDI η=1 \|ΔE\| | norm-only η=0 \|ΔE\| | AMDI η=1 = native cells | norm-only η=0 = native cells |
|---|---|---|---|---|---|---|---|---|---|
| 1200 | 1816128 | 2.33e-07 | 2.33e-07 | 2.33e-07 | 3.41e-08 | 3.41e-08 | 3.41e-08 | yes | yes |
| 704 | 1066176 | 2.33e-07 | 2.33e-07 | 2.33e-07 | 3.41e-08 | 3.41e-08 | 3.41e-08 | no (128) | no (128) |
| 400 | 606528 | 2.33e-07 | 2.33e-07 | 2.33e-07 | 3.41e-08 | 3.41e-08 | 3.41e-08 | no (80) | no (80) |
| 224 | 340416 | 1.06e-05 | 5.47e-07 | 5.47e-07 | 1.11e-05 | 4.51e-08 | 4.51e-08 | no (48) | no (48) |
| 96 | 146880 | 0.000282 | 0.000147 | 0.000147 | 0.000322 | 0.000198 | 0.000198 | no (16) | no (16) |
| 40 | 62208 | 0.00544 | 0.00397 | 0.00397 | 0.0116 | 0.00514 | 0.00514 | no (16) | no (16) |
| 8 | 13824 | 0.12 | 0.12 | 0.12 | 0.189 | 0.189 | 0.189 | yes | yes |

## Budgets (fastest valid candidate selected in the sweep, then re-timed: median of 2 interleaved repeats)

| budget | native crop (param, \|ΔE\|, t s, V nodes) | AMDI η=1 (param, \|ΔE\|, t s, V nodes) | norm-only η=0 (param, \|ΔE\|, t s, V nodes) | same tree | matched pairs (ratio, t_nat/t_m) |
|---|---|---|---|---|---|
| 0.001 | 0.001, 1.11e-05, 2.76, 288 | 134, 1.67e-05, 2.73, 288 | 134, 1.67e-05, 3.32, 288 | [['amdi', 'normonly']] | amdi: 1.001, 0.957; normonly: 1.001, 0.967 |
| 0.0001 | 0.001, 1.11e-05, 2.76, 288 | 134, 1.67e-05, 2.73, 288 | 134, 1.67e-05, 3.32, 288 | [['amdi', 'normonly']] | amdi: 1.001, 0.957; normonly: 1.001, 0.967 |
| 1e-05 | 0.0001, 3.41e-08, 2.10, 288 | 129, 4.92e-07, 2.44, 288 | 120, 3.65e-08, 3.79, 288 | [] | amdi: 1.001, 0.957; normonly: 1.001, 0.967 |
