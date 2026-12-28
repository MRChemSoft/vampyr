# Phase-3 gate on G0, seeded grid (re-examination)

Re-examination on the corrected (seeded) G0 input, done after the first reading of the G1–G3 results.
Command: `OMP_NUM_THREADS=4 python -m vampyr.amdi_divergence --gaussian G0 --out benchmarks/amdi_gaussians/results/divergence_G0_corrected`
(1339 s; log `../divergence_G0_corrected.log`).

## Input provenance (`provenance.json`)

* The benchmark (`amdi_gaussians.prepare_geometry`) and the check (`amdi_divergence.gaussian_reference`) call the same
  routine. In this run both give 4968 nodes and index-set hash `178a586c533a`, and ‖ρ_full − ρ_div‖ = 0.
* That hash is the `topology_hash` of the unpruned control row in `full/G0/raw_sweep.csv`. N₀ and E_unpruned are bitwise
  equal to `full/G0/metadata.json`. This is a **reproduction consistent with the archived data**. No checkpoint of the
  historical full density was stored, so identity of the field values with that run is not verified directly. Identity of
  the index set is verified through the hash.
* The old check (`../divergence_G0/`) used the pre-seed projection. Recomputed here, it has 4840 nodes (hash `8baf5ae542a0`),
  and its counts match the old metadata. The seeded tree is that tree plus 128 nodes at scale −1 (16 families in the far
  field), with none missing. ‖ρ_seeded − ρ_old‖ = 4.7e−30, so N₀ and E are bitwise identical. The topology differs, which
  shifts the path: 620 instead of 604 states, 265 instead of 257 disagreements.

## Rules (same as the old check and phase 1)

* η=0 path. Measured states: the first 3 disagreements, then the first disagreement after 25, 50 and 75 %.
* At the first measured state, candidates are the η=0 and η=1 minima plus the 25/50/75/100 % quantiles of the η=0
  ranking. The list was frozen in `candidates_frozen.json` before any energy was computed. No duplicates occurred.
* Tie rule: finer level first, then lexicographic translation. Symmetry group: C4v about x, the group of the unpruned
  input and box. "Symmetric" below means sites equivalent under the input symmetry (coordinates only); a sequence of
  collapses may already have broken that symmetry, and the invariance of the current state was not tested.
* One copy of the state per candidate and exactly one collapse. Every candidate removes 12 096 independent coefficients.
  |N−2| = 5.0e−13 for all.
* V = P((4π)ρ), E = ½⟨ρ,V⟩, Poisson eps 1e−6 (main) and 1e−7 (tight), read from `metadata.json`.
  D_ij = E_i − E_j comes from one solve per candidate and precision.
* Resolved if |D_main| > 3·max(|D_tight − D_main|, roundoff). The roundoff is ε·|E|·√n, combined in quadrature for the pair.

## Result (`paired_deltas.csv`: all 20 distinct equal-cost pairs; `alternatives.csv`: energies)

| state | pairs | max \|D\| main / tight (Ha) | max \|change\| | threshold (Ha) | resolved |
|---|---|---|---|---|---|
| k=1 (η pair equivalent under the input symmetry, plus 4 quantiles) | 15 | 2.2e−16 / 2.2e−16 | 4.4e−16 | 4.27e−12 | 0 |
| k=2 (input-symmetry-equivalent) | 1 | 0 / 0 | 0 | 4.27e−12 | 0 |
| k=4 (different decision) | 1 | 0 / 0 | 0 | 4.26e−12 | 0 |
| k=156 (different decision) | 1 | 4.4e−16 / 2.2e−16 | 2.2e−16 | 3.70e−12 | 0 |
| k=328 (different decision) | 1 | 2.2e−16 / 2.2e−16 | 0 | 2.93e−12 | 0 |
| k=470 (input-symmetry-equivalent) | 1 | 2.2e−16 / 2.2e−16 | 4.4e−16 | 2.10e−12 | 0 |

* **Deciding pair:** the largest |D|/threshold is k=156, η1−η0: D = −4.4e−16 Ha (main), −2.2e−16 (tight), threshold 3.70e−12 Ha.
  It is a factor ~8000 below the threshold.
* The roundoff term dominates the threshold. All 20 pairs remain unresolved under the combined criterion. If the roundoff
  term is omitted from the pairwise threshold, four one-ulp differences pass because the paired difference is unchanged
  when the Poisson tolerance is tightened: at k=1, `q50_rank237` against `eta0`, `eta1` and `q25_rank118`, and at k=328
  `eta1-eta0` (|D| = 2.2e−16 Ha, change 0). These four comparisons show why the roundoff term is needed.
* All six η choices at k=1, 2 and 4 are near-empty far-field families: ‖δρ‖ between 4e−38 and 8.5e−19. Those disagreements are informative about ordering only. The quantile candidates
  (‖δρ‖ 6e−10 to 3e−8) and the states k=156 and 328 test physical families.

## Decision

The gate is not met: no admissible pair has a resolved energy difference. **Phase 3 stays excluded** under the conditions
tested, with the same outcome as the pre-seed check. The segment RMS and the preliminary c_R = 0 on 60 candidates were not
used for this decision.

## Incomplete passes (both are identity-on-compatible-grid passes, not the direct energy comparisons)

* Old G0 check: the direct comparisons of all 6 states finished ("done in 2197s" in `../divergence_G0.log`). The extra
  pass `--identity-pass --states 0` was terminated at k=0 before writing any row. The re-examination did not rerun it, so
  no identity values are available for G0.
* Helium: the direct comparisons finished for all 6 states. The identity pass finished at k=0
  (`identity_on_grid.csv`, 6 rows; η1−η0 = −4.3e−18 Ha). At k=288 it was stopped after the header line, with no rows.
  States 1, 2, 96 and 193 were never attempted.

## Notes on the archived files

* `paired_deltas.csv` and `divergence.md` of this directory were written before the explicit "not evaluated" verdict and
  the roundoff-only column existed; their `class` labels "symmetry-equivalent sites" correspond to the current
  "input-symmetry-equivalent sites". Values are unchanged.
* The title "frozen helium" of the old `../divergence_G0/divergence.md` is a leftover of the generator; that file is the
  pre-seed G0 check.
