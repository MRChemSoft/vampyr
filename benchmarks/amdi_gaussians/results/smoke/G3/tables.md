# G3: D = 4 bohr, u = (0.2673, 0.5345, 0.8018)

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
