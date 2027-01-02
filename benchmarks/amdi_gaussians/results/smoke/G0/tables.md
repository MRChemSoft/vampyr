# G0: D = 2 bohr, u = (1.0000, 0.0000, 0.0000)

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
