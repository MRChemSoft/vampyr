# G2: D = 4 bohr, u = (1.0000, 0.0000, 0.0000)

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
