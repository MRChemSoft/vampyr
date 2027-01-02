# G1: D = 2 bohr, u = (0.2673, 0.5345, 0.8018)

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
