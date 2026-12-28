| method | param | roles | candidate nodes | V nodes | chunk storage of candidate (MiB, estimate) | measured peak increment: candidate (MiB) | measured peak increment: total incl. Poisson (MiB) |
|---|---|---|---|---|---|---|---|
| native | 0.018214475363959454 | best@0.001, best@0.0001, best@1e-05 | 200 | 392 | 27.5 | 42.2 [42.2, 42.3] | 217.0 [216.8, 217.0] |
| amdi | 360 | best@0.001, best@0.0001, match@0.0001, best@1e-05, match@1e-05 | 200 | 392 | 27.5 | 45.2 [45.2, 45.2] | 219.1 [219.1, 219.1] |
| normonly | 359 | best@0.001, best@0.0001, best@1e-05 | 208 | 392 | 27.5 | 45.2 [45.1, 45.2] | 219.1 [219.0, 219.1] |
| native | 0.04641588833612782 | match@0.001 | 136 | 584 | 27.5 | 42.3 [42.3, 42.3] | 239.0 [239.0, 239.0] |
| amdi | 368 | match@0.001 | 136 | 584 | 27.5 | 45.2 [45.2, 45.2] | 241.2 [241.0, 241.3] |
| native | 0.021544346900318846 | match@0.0001, match@1e-05 | 200 | 392 | 27.5 | 42.3 [42.3, 42.3] | 216.9 [216.9, 216.9] |
| native | 0.0 | unpruned | 3080 | 392 | 54.9 | 42.3 [42.3, 42.3] | 256.0 [256.0, 256.1] |
