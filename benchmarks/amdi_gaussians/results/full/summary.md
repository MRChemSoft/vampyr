# Two Gaussians: summary over geometries

**Run notes** (`run_notes.txt`): Full run executed alone on the machine (Intel i5-8257U, 4 cores, OMP_NUM_THREADS=4).

Per-geometry tables (`G*/tables.md`, regenerated from the CSVs). Budget rows show, for each method, the fastest candidate within the budget selected in the sweep (one timing) and then re-timed (5 interleaved repeats): those candidates are not at equal error. Matched pairs are the equal-error comparison; same-tree flags, error ratios and timing dispersion are in `cross_summary.md`.

## G0: D = 2 bohr, u = (1.0000, 0.0000, 0.0000)

Unpruned: 4968 nodes, N−2 = -5.0e-13, E = 1.550306131631, E_ex = 1.550306133181, E−E_ex = -1.55e-09 Ha, RMS(V−V_ex) on segment = 1.30e-06.
Resolution: |E−E_ex| floor 4.7e-09 Ha (pruning-induced floor 4.7e-09); segment RMS floor 1.3e-06 (pruning-induced 1.3e-06); supported budgets [0.001, 0.0001, 1e-05].

## Equal size (node counts reached by native crop)

| nodes | coefs | native crop RMS(V−V_ex) | AMDI η=1 RMS(V−V_ex) | norm-only η=0 RMS(V−V_ex) | native crop \|ΔE\| | AMDI η=1 \|ΔE\| | norm-only η=0 \|ΔE\| | AMDI η=1 = native cells | norm-only η=0 = native cells |
|---|---|---|---|---|---|---|---|---|---|
| 4968 | 7513344 | 1.3e-06 | 1.3e-06 | 1.3e-06 | 1.55e-09 | 1.55e-09 | 1.55e-09 | yes | yes |
| 1416 | 2142720 | 1.3e-06 | 1.3e-06 | 1.3e-06 | 1.55e-09 | 1.55e-09 | 1.55e-09 | no (384) | no (384) |
| 1000 | 1513728 | 1.3e-06 | 1.3e-06 | 1.3e-06 | 1.55e-09 | 1.55e-09 | 1.55e-09 | no (128) | no (128) |
| 840 | 1271808 | 1.3e-06 | 1.3e-06 | 1.3e-06 | 1.56e-09 | 1.55e-09 | 1.55e-09 | no (192) | no (192) |
| 680 | 1029888 | 1.3e-06 | 1.3e-06 | 1.3e-06 | 1.56e-09 | 1.55e-09 | 1.55e-09 | no (192) | no (192) |
| 552 | 836352 | 1.3e-06 | 1.3e-06 | 1.3e-06 | 1.56e-09 | 1.55e-09 | 1.55e-09 | no (192) | no (192) |
| 424 | 642816 | 1.3e-06 | 1.3e-06 | 1.3e-06 | 1.56e-09 | 1.55e-09 | 1.55e-09 | no (64) | no (64) |
| 360 | 546048 | 1.3e-06 | 1.3e-06 | 1.3e-06 | 1.55e-09 | 1.56e-09 | 1.56e-09 | no (64) | no (64) |
| 328 | 497664 | 1.3e-06 | 1.3e-06 | 1.3e-06 | 1.55e-09 | 1.55e-09 | 1.55e-09 | yes | yes |
| 296 | 449280 | 7.65e-06 | 1.3e-06 | 1.3e-06 | 1.58e-09 | 2.21e-09 | 2.21e-09 | no (64) | no (64) |
| 264 | 400896 | 7.64e-06 | 7.64e-06 | 7.64e-06 | 2.24e-09 | 2.24e-09 | 2.24e-09 | yes | yes |
| 200 | 304128 | 0.000106 | 0.000106 | 0.000106 | 2.11e-07 | 2.11e-07 | 2.11e-07 | yes | yes |
| 136 | 207360 | 0.00208 | 0.000918 | 0.000918 | 0.00223 | 8.39e-05 | 8.39e-05 | no (64) | no (64) |
| 104 | 158976 | 0.00209 | 0.00209 | 0.00209 | 0.00224 | 0.00224 | 0.00224 | yes | yes |
| 8 | 13824 | 0.144 | 0.144 | 0.144 | 0.0352 | 0.0352 | 0.0352 | yes | yes |

## Budgets (fastest valid candidate selected in the sweep, then re-timed: median of 5 interleaved repeats)

| budget | native crop (param, \|ΔE\|, t s, V nodes) | AMDI η=1 (param, \|ΔE\|, t s, V nodes) | norm-only η=0 (param, \|ΔE\|, t s, V nodes) | same tree | matched pairs (ratio, t_nat/t_m) |
|---|---|---|---|---|---|
| 0.001 | 0.00464, 2.11e-07, 3.86, 552 | 595, 1.63e-07, 4.06, 552 | 596, 2.11e-07, 4.13, 552 | [['native', 'normonly']] | amdi: 1.000, 0.958; normonly: 1.000, 0.936 |
| 0.0001 | 0.00464, 2.11e-07, 3.86, 552 | 595, 1.63e-07, 4.06, 552 | 596, 2.11e-07, 4.13, 552 | [['native', 'normonly']] | amdi: 1.000, 0.958; normonly: 1.000, 0.936 |
| 1e-05 | 0.00464, 2.11e-07, 3.86, 552 | 595, 1.63e-07, 4.06, 552 | 596, 2.11e-07, 4.13, 552 | [['native', 'normonly']] | amdi: 1.000, 0.958; normonly: 1.000, 0.936 |


## G1: D = 2 bohr, u = (0.2673, 0.5345, 0.8018)

Unpruned: 4928 nodes, N−2 = -7.1e-11, E = 1.550306130256, E_ex = 1.550306133181, E−E_ex = -2.92e-09 Ha, RMS(V−V_ex) on segment = 1.21e-06.
Resolution: |E−E_ex| floor 2.9e-09 Ha (pruning-induced floor 2.6e-09); segment RMS floor 1.2e-06 (pruning-induced 1.2e-06); supported budgets [0.001, 0.0001, 1e-05].

## Equal size (node counts reached by native crop)

| nodes | coefs | native crop RMS(V−V_ex) | AMDI η=1 RMS(V−V_ex) | norm-only η=0 RMS(V−V_ex) | native crop \|ΔE\| | AMDI η=1 \|ΔE\| | norm-only η=0 \|ΔE\| | AMDI η=1 = native cells | norm-only η=0 = native cells |
|---|---|---|---|---|---|---|---|---|---|
| 4928 | 7452864 | 1.21e-06 | 1.21e-06 | 1.21e-06 | 2.92e-09 | 2.92e-09 | 2.92e-09 | yes | yes |
| 1392 | 2106432 | 1.21e-06 | 1.21e-06 | 1.21e-06 | 2.92e-09 | 2.92e-09 | 2.92e-09 | no (416) | no (416) |
| 960 | 1453248 | 1.21e-06 | 1.21e-06 | 1.21e-06 | 2.93e-09 | 2.92e-09 | 2.92e-09 | no (224) | no (224) |
| 760 | 1150848 | 1.21e-06 | 1.21e-06 | 1.21e-06 | 2.93e-09 | 2.92e-09 | 2.92e-09 | no (128) | no (128) |
| 656 | 993600 | 1.21e-06 | 1.21e-06 | 1.21e-06 | 2.93e-09 | 2.92e-09 | 2.92e-09 | no (128) | no (128) |
| 536 | 812160 | 1.21e-06 | 1.21e-06 | 1.21e-06 | 2.93e-09 | 2.93e-09 | 2.93e-09 | no (80) | no (80) |
| 448 | 679104 | 1.21e-06 | 1.21e-06 | 1.21e-06 | 2.93e-09 | 2.93e-09 | 2.93e-09 | no (48) | no (48) |
| 400 | 606528 | 1.21e-06 | 1.21e-06 | 1.21e-06 | 2.93e-09 | 2.93e-09 | 2.93e-09 | no (32) | no (32) |
| 328 | 497664 | 1.2e-06 | 1.21e-06 | 1.21e-06 | 2.9e-09 | 2.95e-09 | 2.95e-09 | no (16) | no (16) |
| 288 | 437184 | 1.24e-06 | 1.2e-06 | 1.2e-06 | 2.87e-09 | 3.02e-09 | 3.02e-09 | no (16) | no (16) |
| 280 | 425088 | 1.24e-06 | 1.24e-06 | 1.24e-06 | 2.89e-09 | 2.89e-09 | 2.89e-09 | yes | yes |
| 256 | 388800 | 1.22e-06 | 1.24e-06 | 1.24e-06 | 3.04e-09 | 4.33e-09 | 4.33e-09 | no (16) | no (16) |
| 208 | 316224 | 1.99e-05 | 1.82e-05 | 1.82e-05 | 8.04e-07 | 4.23e-08 | 4.23e-08 | no (16) | no (16) |
| 112 | 171072 | 0.00292 | 0.00154 | 0.00154 | 0.00255 | 0.000725 | 0.000725 | no (64) | no (64) |
| 72 | 110592 | 0.00853 | 0.00405 | 0.00405 | 0.00834 | 0.00346 | 0.00346 | no (32) | no (32) |
| 40 | 62208 | 0.0366 | 0.0115 | 0.0115 | 0.0392 | 0.0117 | 0.0117 | no (16) | no (16) |
| 8 | 13824 | 0.174 | 0.174 | 0.174 | 0.14 | 0.14 | 0.14 | yes | yes |

## Budgets (fastest valid candidate selected in the sweep, then re-timed: median of 5 interleaved repeats)

| budget | native crop (param, \|ΔE\|, t s, V nodes) | AMDI η=1 (param, \|ΔE\|, t s, V nodes) | norm-only η=0 (param, \|ΔE\|, t s, V nodes) | same tree | matched pairs (ratio, t_nat/t_m) |
|---|---|---|---|---|---|
| 0.001 | 0.00464, 8.04e-07, 7.31, 568 | 591, 2.66e-07, 7.05, 568 | 586, 1.02e-08, 7.31, 568 | [] | amdi: 1.058, 0.927; normonly: 1.058, 0.912 |
| 0.0001 | 0.00464, 8.04e-07, 7.31, 568 | 591, 2.66e-07, 7.05, 568 | 586, 1.02e-08, 7.31, 568 | [] | amdi: 1.058, 0.927; normonly: 1.058, 0.912 |
| 1e-05 | 0.00464, 8.04e-07, 7.31, 568 | 591, 2.66e-07, 7.05, 568 | 586, 1.02e-08, 7.31, 568 | [] | amdi: 1.058, 0.927; normonly: 1.058, 0.912 |


## G2: D = 4 bohr, u = (1.0000, 0.0000, 0.0000)

Unpruned: 5224 nodes, N−2 = -2.2e-11, E = 1.329938740301, E_ex = 1.329938742365, E−E_ex = -2.06e-09 Ha, RMS(V−V_ex) on segment = 6.53e-07.
Resolution: |E−E_ex| floor 8.8e-09 Ha (pruning-induced floor 8.8e-09); segment RMS floor 8.1e-07 (pruning-induced 8.1e-07); supported budgets [0.001, 0.0001, 1e-05].

## Equal size (node counts reached by native crop)

| nodes | coefs | native crop RMS(V−V_ex) | AMDI η=1 RMS(V−V_ex) | norm-only η=0 RMS(V−V_ex) | native crop \|ΔE\| | AMDI η=1 \|ΔE\| | norm-only η=0 \|ΔE\| | AMDI η=1 = native cells | norm-only η=0 = native cells |
|---|---|---|---|---|---|---|---|---|---|
| 5224 | 7900416 | 6.53e-07 | 6.53e-07 | 6.53e-07 | 2.06e-09 | 2.06e-09 | 2.06e-09 | yes | yes |
| 1576 | 2384640 | 6.53e-07 | 6.53e-07 | 6.53e-07 | 2.06e-09 | 2.06e-09 | 2.06e-09 | no (192) | no (192) |
| 1064 | 1610496 | 6.53e-07 | 6.53e-07 | 6.53e-07 | 2.06e-09 | 2.06e-09 | 2.06e-09 | no (256) | no (256) |
| 840 | 1271808 | 6.53e-07 | 6.53e-07 | 6.53e-07 | 2.06e-09 | 2.06e-09 | 2.06e-09 | no (128) | no (128) |
| 776 | 1175040 | 6.53e-07 | 6.53e-07 | 6.53e-07 | 2.06e-09 | 2.06e-09 | 2.06e-09 | no (128) | no (128) |
| 648 | 981504 | 6.53e-07 | 6.53e-07 | 6.53e-07 | 2.05e-09 | 2.06e-09 | 2.06e-09 | no (64) | no (64) |
| 488 | 739584 | 6.53e-07 | 6.53e-07 | 6.53e-07 | 2.05e-09 | 2.06e-09 | 2.06e-09 | no (64) | no (64) |
| 424 | 642816 | 6.53e-07 | 6.53e-07 | 6.53e-07 | 2.11e-09 | 2.12e-09 | 2.12e-09 | no (64) | no (64) |
| 328 | 497664 | 6.74e-07 | 6.74e-07 | 6.74e-07 | 2.13e-09 | 2.13e-09 | 2.13e-09 | yes | yes |
| 296 | 449280 | 6.74e-07 | 6.74e-07 | 6.74e-07 | 2.27e-09 | 2.27e-09 | 2.27e-09 | yes | yes |
| 264 | 400896 | 4.01e-06 | 1.41e-06 | 1.41e-06 | 1.53e-07 | 6.34e-09 | 6.34e-09 | no (64) | no (64) |
| 232 | 352512 | 4.19e-06 | 4.19e-06 | 4.19e-06 | 1.57e-07 | 1.57e-07 | 1.57e-07 | yes | yes |
| 168 | 255744 | 0.000763 | 0.000763 | 0.000763 | 3.78e-05 | 3.78e-05 | 3.78e-05 | yes | yes |
| 136 | 207360 | 0.009 | 0.00077 | 0.00077 | 0.00476 | 5.2e-05 | 5.2e-05 | no (64) | no (64) |
| 104 | 158976 | 0.009 | 0.009 | 0.009 | 0.00477 | 0.00477 | 0.00477 | yes | yes |
| 8 | 13824 | 0.135 | 0.135 | 0.135 | 0.126 | 0.126 | 0.126 | yes | yes |

## Budgets (fastest valid candidate selected in the sweep, then re-timed: median of 5 interleaved repeats)

| budget | native crop (param, \|ΔE\|, t s, V nodes) | AMDI η=1 (param, \|ΔE\|, t s, V nodes) | norm-only η=0 (param, \|ΔE\|, t s, V nodes) | same tree | matched pairs (ratio, t_nat/t_m) |
|---|---|---|---|---|---|
| 0.001 | 0.00464, 1.57e-07, 5.58, 552 | 628, 6.38e-07, 5.91, 552 | 628, 6.38e-07, 6.04, 552 | [['amdi', 'normonly']] | amdi: 1.000, 0.941; normonly: 1.000, 0.930 |
| 0.0001 | 0.00464, 1.57e-07, 5.58, 552 | 628, 6.38e-07, 5.91, 552 | 628, 6.38e-07, 6.04, 552 | [['amdi', 'normonly']] | amdi: 1.000, 0.941; normonly: 1.000, 0.930 |
| 1e-05 | 0.00464, 1.57e-07, 5.58, 552 | 628, 6.38e-07, 5.91, 552 | 628, 6.38e-07, 6.04, 552 | [['amdi', 'normonly']] | amdi: 1.000, 1.523; normonly: 1.000, 1.314 |


## G3: D = 4 bohr, u = (0.2673, 0.5345, 0.8018)

Unpruned: 5264 nodes, N−2 = -3.6e-11, E = 1.329938739946, E_ex = 1.329938742365, E−E_ex = -2.42e-09 Ha, RMS(V−V_ex) on segment = 1.58e-07.
Resolution: |E−E_ex| floor 2.4e-09 Ha (pruning-induced floor 2.2e-09); segment RMS floor 1.6e-07 (pruning-induced 1.6e-07); supported budgets [0.001, 0.0001, 1e-05].

## Equal size (node counts reached by native crop)

| nodes | coefs | native crop RMS(V−V_ex) | AMDI η=1 RMS(V−V_ex) | norm-only η=0 RMS(V−V_ex) | native crop \|ΔE\| | AMDI η=1 \|ΔE\| | norm-only η=0 \|ΔE\| | AMDI η=1 = native cells | norm-only η=0 = native cells |
|---|---|---|---|---|---|---|---|---|---|
| 5264 | 7960896 | 1.58e-07 | 1.58e-07 | 1.58e-07 | 2.42e-09 | 2.42e-09 | 2.42e-09 | yes | yes |
| 1504 | 2275776 | 1.58e-07 | 1.58e-07 | 1.58e-07 | 2.42e-09 | 2.42e-09 | 2.42e-09 | no (400) | no (400) |
| 1056 | 1598400 | 1.58e-07 | 1.58e-07 | 1.58e-07 | 2.42e-09 | 2.42e-09 | 2.42e-09 | no (224) | no (224) |
| 848 | 1283904 | 1.58e-07 | 1.58e-07 | 1.58e-07 | 2.42e-09 | 2.42e-09 | 2.42e-09 | no (128) | no (128) |
| 704 | 1066176 | 1.58e-07 | 1.58e-07 | 1.58e-07 | 2.42e-09 | 2.42e-09 | 2.42e-09 | no (144) | no (144) |
| 576 | 872640 | 1.58e-07 | 1.58e-07 | 1.58e-07 | 2.44e-09 | 2.42e-09 | 2.42e-09 | no (128) | no (128) |
| 464 | 703296 | 1.58e-07 | 1.58e-07 | 1.58e-07 | 2.45e-09 | 2.43e-09 | 2.43e-09 | no (80) | no (80) |
| 400 | 606528 | 1.58e-07 | 1.58e-07 | 1.58e-07 | 2.42e-09 | 2.43e-09 | 2.43e-09 | no (80) | no (80) |
| 312 | 473472 | 1.69e-07 | 1.69e-07 | 1.69e-07 | 2.43e-09 | 2.46e-09 | 2.46e-09 | no (32) | no (32) |
| 256 | 388800 | 3.39e-07 | 1.69e-07 | 1.69e-07 | 9.98e-09 | 2.63e-09 | 2.63e-09 | no (32) | no (32) |
| 224 | 340416 | 1.05e-05 | 5.42e-07 | 5.42e-07 | 1.1e-05 | 1.39e-08 | 1.39e-08 | no (48) | no (48) |
| 176 | 267840 | 7.47e-05 | 1.14e-05 | 1.14e-05 | 9.18e-05 | 1.32e-07 | 1.32e-07 | no (80) | no (80) |
| 120 | 183168 | 0.000137 | 7.31e-05 | 7.31e-05 | 0.000182 | 9.58e-05 | 9.58e-05 | no (32) | no (32) |
| 96 | 146880 | 0.000282 | 0.000147 | 0.000147 | 0.000322 | 0.000198 | 0.000198 | no (16) | no (16) |
| 48 | 74304 | 0.00406 | 0.00374 | 0.00374 | 0.0104 | 0.00205 | 0.00205 | no (32) | no (32) |
| 40 | 62208 | 0.00544 | 0.00397 | 0.00397 | 0.0116 | 0.00514 | 0.00514 | no (16) | no (16) |
| 8 | 13824 | 0.12 | 0.12 | 0.12 | 0.189 | 0.189 | 0.189 | yes | yes |

## Budgets (fastest valid candidate selected in the sweep, then re-timed: median of 5 interleaved repeats)

| budget | native crop (param, \|ΔE\|, t s, V nodes) | AMDI η=1 (param, \|ΔE\|, t s, V nodes) | norm-only η=0 (param, \|ΔE\|, t s, V nodes) | same tree | matched pairs (ratio, t_nat/t_m) |
|---|---|---|---|---|---|
| 0.001 | 0.001, 1.1e-05, 5.07, 656 | 637, 4.63e-07, 4.90, 648 | 636, 1.32e-07, 4.90, 648 | [] | amdi: 1.090, 0.921; normonly: 1.090, 0.915 |
| 0.0001 | 0.001, 1.1e-05, 5.07, 656 | 637, 4.63e-07, 4.90, 648 | 636, 1.32e-07, 4.90, 648 | [] | amdi: 1.043, 1.009; normonly: 1.043, 1.039 |
| 1e-05 | 0.000464, 9.98e-09, 5.13, 656 | 637, 4.63e-07, 4.90, 648 | 636, 1.32e-07, 4.90, 648 | [] | amdi: 1.004, 0.986; normonly: 1.004, 1.010 |
