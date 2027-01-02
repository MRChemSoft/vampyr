# Two Gaussians: Hartree potential between the centres, AMDI vs native crop

Scope: phases 2 (two-Gaussian benchmark) and 3 (decision on a Coulomb indicator) of the AMDI follow-up study.
The phase-1 helium diagnostics are documented in `benchmarks/amdi_helium/README.md` (section *Follow-up*).

Results: full run of 2026-12-27 (`results/full/`), smoke run (`results/smoke/`), phase-3 gate on G0
(`results/divergence_G0_corrected/`). Code on top of the helium commit `d4be4b9` on branch `amdi`.

## How to cite AMDI

If you use the graph-guided AMDI algorithm, please cite
C. Tantardini, S. R. Jensen, R. Di Remigio Eikås and J. H. Beck,
[*State-Dependent Diffusion Operators on Adaptive Multiresolution Trees*](https://arxiv.org/abs/2610.01809),
arXiv:2610.01809 [math.NA] (2026), DOI [10.48550/arXiv.2610.01809](https://doi.org/10.48550/arXiv.2610.01809).
Corresponding author: Christian Tantardini <christiantantardini@ymail.com>.
The first graph-guided selection in a Python process (`amdi_graph.rank_collapses` or `rank_full_rebuild` with
`eta != 0`, `amdi_divergence.state_ranking`, `amdi_gaussians.rank_coulomb` with `use_graph=True`) prints this
reference once to stderr (`src/vampyr/amdi_citation.py`); stdout, native crop and the `eta=0` norm-only control are
unaffected. Archived logs predate the notice.

## Quickstart (tested on macOS from a fresh clone)

Requirements: macOS with Git, Xcode Command Line Tools and Conda; network access for CMake to fetch the pinned MRCPP
source. Run from a directory where `vampyr-amdi` does not exist; the Conda environment is created once.

```bash
git clone --single-branch --branch amdi https://github.com/Christian48596/vampyr.git vampyr-amdi
cd vampyr-amdi
git rev-parse HEAD

conda create -y -n vampyr-amdi-smoke --override-channels -c conda-forge \
  python=3.12 'cmake>=3.22,<4' ninja cxx-compiler 'eigen>=3.4,<4' \
  llvm-openmp pybind11 numpy scipy matplotlib pytest pytest-cov pip
conda activate vampyr-amdi-smoke
unset PYTHONPATH PYTHONHOME
export PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=4
export MPLBACKEND=Agg

cmake -S . -B build -G Ninja \
  -DCMAKE_BUILD_TYPE=Release \
  -DBUILD_TESTING=ON \
  -DCMAKE_DISABLE_FIND_PACKAGE_MRCPP=TRUE \
  -DPython_EXECUTABLE="$CONDA_PREFIX/bin/python" \
  -DCMAKE_PREFIX_PATH="$CONDA_PREFIX"
cmake --build build --parallel 4
export PYTHONPATH="$PWD/build/lib/python3.12/site-packages"

python - <<'PY'
from pathlib import Path
import vampyr._vampyr as ext
from vampyr import amdi_gaussians, vampyr3d

root = Path.cwd().resolve()
build = root / "build"
extension = Path(ext.__file__).resolve()
driver = Path(amdi_gaussians.__file__).resolve()
assert extension.is_relative_to(build), extension
assert driver.is_relative_to(root / "src" / "vampyr") or driver.is_relative_to(build), driver
print(extension.relative_to(root), driver.relative_to(root), sep="\n")
assert hasattr(vampyr3d.amdi, "node_table")
PY

ctest --test-dir build --output-on-failure --no-tests=error

mkdir -p benchmarks/amdi_gaussians/results/runs
run_dir=$(mktemp -d "$PWD/benchmarks/amdi_gaussians/results/runs/colleague.XXXXXX")
out="$run_dir/smoke"
python -m vampyr.amdi_gaussians --mode smoke --geoms G0,G1,G2,G3 --out "$out"
python - "$out" <<'PY'
from pathlib import Path
import sys

out = Path(sys.argv[1])
files = [out / "cross_summary.md", out / "gaussians_summary.png"]
files += [out / geom / "raw_sweep.csv" for geom in ("G0", "G1", "G2", "G3")]
for path in files:
    if not path.is_file() or path.stat().st_size == 0:
        raise SystemExit(f"Missing or empty smoke output: {path}")
print(*files[:2], sep="\n")
PY

# optional: regenerate the smoke report from its raw files, and verify the archived full results
python -m vampyr.amdi_gaussians --report-only --out "$out"
python benchmarks/amdi_gaussians/verify_full.py benchmarks/amdi_gaussians/results/full "$run_dir/verify_archived_full"
```

The smoke run (about 8 min on a 4-core laptop) is a functional check: its summary is
`$out/cross_summary.md` and its figure `$out/gaussians_summary.png`. Performance statements use the archived full run:
`benchmarks/amdi_gaussians/results/full/cross_summary.md` and `benchmarks/amdi_gaussians/results/full/gaussians_summary.png`.
The Gaussian benchmark needs no helium density tree. To pin the tested release later: `git switch --detach <published-sha>`.

## Code

| file | content |
|---|---|
| `src/vampyr/amdi_gaussians.py` | analytic model, seeded projection, three arms (+ optional Coulomb selectors), equal-size comparison, budgets, re-timing, tables, figure; CLI |
| `src/vampyr/amdi_divergence.py` | instrumented selector, forks of one common state, paired deltas, resumable identity on compatible grids (helium and `--gaussian G0`) |
| `benchmarks/amdi_gaussians/verify_full.py` | independent re-derivation of the tables from the CSVs; exits 1 on any inconsistency |
| `src/vampyr/tests/test_amdi_extensions.py` | 20 tests: enumeration-order independence; symmetry images and explicit group; resolution criterion ("not evaluated" without the tight precision); percentile ranks; analytic values; projection charge; local Coulomb product = full `vp.dot`, with a positive control ⟨ρ, ρ_m − ρ⟩ = −‖ρ_m − ρ‖²; deterministic Coulomb ranking; same seeded G0 input from both entry points; identity pass resumed over two invocations, repeated state, incompatible states refused, archived helium k=0 rows kept; verifier on the archive, a deleted row and an altered value; report refusing mixed configurations; path placeholders |

The arms reuse the helium implementation unchanged (`amdi_helium.native_candidate`, `amdi_candidate`,
`amdi_graph.rank_collapses`, `vampyr3d.amdi.collapse_families_inplace`).

## Commands (conda env `vampyr-amdi`, `OMP_NUM_THREADS=4`, `PYTHONPATH=build/lib/python3.12/site-packages`)

Reproduction from a clean clone (module built in `build/`); every script writes **new** timestamped directories under
`results/runs/` (ignored by git) and never overwrites the published results:

```sh
benchmarks/amdi_gaussians/run_gaussians.sh    # two Gaussians alone: G0 phase-3 check, smoke, full, verify_full.py
benchmarks/amdi_gaussians/run_all.sh          # helium phase 1 first, then run_gaussians.sh
```

`run_all.sh` needs the frozen helium density of the full helium run, which git does not track:
`benchmarks/amdi_helium/results/full/{rho0.tree,metadata.json,paths.json}`, written by
`python -m vampyr.amdi_helium --mode full --out benchmarks/amdi_helium/results/full` (`benchmarks/amdi_helium/run_all.sh`).
The script stops with that command if the file is missing; `amdi_divergence` checks the density against the archived
reference (node counts, N₀, E_ref) before measuring.

Commands that produced the published results:

```sh
python -m vampyr.amdi_divergence --gaussian G0 --out benchmarks/amdi_gaussians/results/divergence_G0_corrected   # phase-3 gate, seeded grid
#   historical pre-seed check, kept for provenance: same command with --out .../divergence_G0 (before the projection fix)
python -m vampyr.amdi_gaussians --mode smoke --out benchmarks/amdi_gaussians/results/smoke
python -m vampyr.amdi_gaussians --mode full  --out benchmarks/amdi_gaussians/results/full
python -m vampyr.amdi_gaussians --report-only --out benchmarks/amdi_gaussians/results/full    # tables, summaries, figure from raw files
python benchmarks/amdi_gaussians/verify_full.py benchmarks/amdi_gaussians/results/full benchmarks/amdi_gaussians/results/full/verification
python -m vampyr.amdi_gaussians --mode full --phase3 on --out ...                             # phase 3, not run (see below)
```

Run directories. `amdi_gaussians` refuses an `--out` that already holds results; `--resume` adds or redoes geometries only
with the configuration stored there (`locked_config.json`, written after G0), and lists the differing keys otherwise
(`--allow-config-mismatch` records them in `run_metadata.resume-<time>.json`, and the report then refuses to aggregate).
`--report-only` regenerates `G*/tables.md`, `summary.md`, `cross_summary.md` and the figure from the raw files of one run
directory: every number and statement in them, including repeats, same-tree pairs and timing spread, is computed from
that run. The interpretation below belongs to the published full run of 2026-12-27; rerun `verify_full.py` after any
regeneration. `run_notes.txt` holds conditions the data cannot show: the smoke run was executed while the phase-1
diagnostics were running (its timings are not usable); the full run ran alone on the machine (Intel i5-8257U, 4 cores).
Published metadata and logs use the placeholders `<repo>`, `<python-env>` and `~` for user-specific paths.

## Model and conventions

ρ = Σ q_i (α_i/π)^{3/2} e^{−α_i s_i²}, q = (1, 1), α = (4, 0.5) bohr⁻², R_{1,2} = ∓D u/2;
V_ex = Σ q_i erf(√α_i s_i)/s_i; E_ex = Σ q_i² √(α_i/2π) + q₁q₂ erf(κD)/D.
Checks (`run_metadata.json`): E_ex(2) = 1.5503061331807837, E_ex(4) = 1.329938742365447 (exact to the digit),
coincident limit 1.8322321306404188 (D = 1e−7 differs by 1.3e−15), V_ex on the segment invariant under rotation (4e−16).
Energy convention as for helium: `V = P((4π)ρ)`, `E = ½⟨ρ,V⟩`, `P = PoissonOperator(mra, 1e−6)`; box [−20,20]³, order 5.

* **Projection.** Started from the 8 roots alone the adaptive projection misses part of the α=4 Gaussian when its centre
  lies on a coarse cell boundary: |N−2| stalls at 7.2e−9 (G2) or 2.7e−6 (oblique, callable projection) whatever the
  precision. Each Gaussian is therefore projected on the grid of a wide proxy Gaussian (α=0.5, prec 1e−4) at the same centre,
  then the two trees are summed exactly on the union grid. Charge is never corrected; `proj_prec` is tightened only if
  |N−2| > 1e−10 (not needed in full mode: 1e−7 everywhere).
* **Primary observable**: RMS and max of V_m − V_ex on 65 equispaced points R₁ + t(R₂−R₁), 0.1 ≤ t ≤ 0.9, identical for all
  methods of a geometry. It samples the potential on that segment only: an equal RMS does not prove equal 3D fields. Also stored: the same against the unpruned potential (pruning-induced part), |E_m − E_ex|,
  E_m − E_unpruned, V output nodes, topology hash.
* **Resolution** (per geometry, `metadata.json → convergence`): projection ×0.1, Poisson ×0.1, box 32 (G0, G2).
  Energy floor = max(|E_unpruned − E_ex|, changes); segment-RMS floor = changes of the unpruned potential on tightening.
  Both floors are estimated on the unpruned tree; the pruned trees were not re-run at a tighter Poisson precision.
* **Equal size**: node counts actually reached by native crop; the collapse arms are evaluated at merges (n₀−n)/8,
  so node and coefficient counts are identical; cells compared as sets of (scale, translation).
* **Budgets** 10⁻³, 10⁻⁴, 10⁻⁵ Ha on |E − E_ex| (all supported, floors 2.4e−9 … 8.8e−9 Ha). Per method, the candidate
  selected in the sweep (one timing per candidate: the fastest within the budget), then re-timed; matched pairs with
  error ratio ≤ 1.10 above the floor. Re-timing: warm-up + 5 interleaved randomized repeats (smoke: 2), same threads and
  operator. Only the selected candidates are re-timed: a comparison of the medians of *all* qualifying candidates would
  need additional measurements. Timed: copy, graph, ranking, collapses, Poisson, energy. Not timed: analytic evaluations, 65-point line, I/O.
* Parameters were fixed before G1–G3 (`results/full/locked_config.json`, written after G0).

## Results (full run, 2026-12-27; `results/full/`)

Unpruned inputs:

| geom | D, u | nodes | N−2 | E−E_ex (Ha) | RMS(V−V_ex) | E floor | RMS floor |
|---|---|---|---|---|---|---|---|
| G0 | 2, x | 4968 | −5.0e−13 | −1.55e−9 | 1.30e−6 | 4.7e−9 | 1.3e−6 |
| G1 | 2, (1,2,3)/√14 | 4928 | −7.1e−11 | −2.92e−9 | 1.21e−6 | 2.9e−9 | 1.2e−6 |
| G2 | 4, x | 5224 | −2.2e−11 | −2.06e−9 | 6.53e−7 | 8.8e−9 | 8.1e−7 |
| G3 | 4, (1,2,3)/√14 | 5264 | −3.6e−11 | −2.42e−9 | 1.58e−7 | 2.4e−9 | 1.6e−7 |

Every candidate of every arm has N − N₀ = 0 exactly.

**Equal size** (`results/full/cross_summary.md`, `G*/same_size.csv`, `G*/tables.md`; resolved = segment-RMS difference
> 3× the segment-RMS floor of the unpruned tree):

| geom | levels | AMDI ≠ native cells | AMDI better (resolved) | native better (resolved) | η=1 ≠ η=0 cells | η=1 vs η=0 RMS resolved |
|---|---|---|---|---|---|---|
| G0 | 15 | 9 | 2 | 0 | 1 | 0 |
| G1 | 17 | 14 | 3 | 0 | 0 | 0 |
| G2 | 16 | 9 | 2 | 0 | 2 | 0 |
| G3 | 17 | 15 | 6 | 0 | 0 | 0 |

Resolved levels (RMS of V−V_ex on the segment; |E−E_ex| in brackets):

| geom | nodes (coefs) | native crop | AMDI η=1 = norm-only η=0 |
|---|---|---|---|
| G0 | 296 (449 280) | 7.65e−6 (1.6e−9) | 1.30e−6 (2.2e−9) |
| G0 | 136 (207 360) | 2.08e−3 (2.2e−3) | 9.18e−4 (8.4e−5) |
| G1 | 112 (171 072) | 2.92e−3 (2.6e−3) | 1.54e−3 (7.3e−4) |
| G1 | 72 / 40 | 8.5e−3 / 3.7e−2 | 4.1e−3 / 1.2e−2 |
| G2 | 264 (400 896) | 4.01e−6 (1.5e−7) | 1.41e−6 (6.3e−9) |
| G2 | 136 (207 360) | 9.0e−3 (4.8e−3) | 7.7e−4 (5.2e−5) |
| G3 | 224 (340 416) | 1.05e−5 (1.1e−5) | 5.42e−7 (1.4e−8) |
| G3 | 176 (267 840) | 7.47e−5 (9.2e−5) | 1.14e−5 (1.3e−7) |
| G3 | 120 / 96 / 48 / 40 | 1.4e−4 / 2.8e−4 / 4.1e−3 / 5.4e−3 | 7.3e−5 / 1.5e−4 / 3.7e−3 / 4.0e−3 |

**Budgets** (candidate selected in the sweep and then re-timed, median [min, max] of 5; every budget selects the same
candidate within a geometry, except native at G3 1e−5):

| geom | native: \|ΔE\|, t | AMDI η=1: \|ΔE\|, t | norm-only η=0: \|ΔE\|, t | t_nat/t_AMDI | matched pairs (err ratio, t_nat/t_AMDI) |
|---|---|---|---|---|---|
| G0 | 2.11e−7, 3.86 s [3.77, 3.93] | 1.63e−7, 4.06 s [4.04, 4.17] | 2.11e−7, 4.13 s | 0.95 | 1.000, 0.96 (η=1 596 is the native tree) |
| G1 | 8.04e−7, 7.31 s [7.05, 7.49] | 2.66e−7, 7.05 s [6.90, 7.11] | 1.02e−8, 7.31 s | 1.04 | 1.058, 0.93 |
| G2 | 1.57e−7, 5.58 s [3.52, 6.21] | 6.38e−7, 5.91 s [3.60, 7.84] | 6.38e−7, 6.04 s | 0.94 | 1.000, 0.94 (1e−3, 1e−4); 1.000, 1.52 (1e−5); both pairs: identical trees |
| G3 (1e−3, 1e−4) | 1.10e−5, 5.07 s [5.05, 5.34] | 4.63e−7, 4.90 s [4.68, 5.01] | 1.32e−7, 4.90 s | 1.03 | 1.090, 0.92; 1.043, 1.01 |
| G3 (1e−5) | 9.98e−9, 5.13 s [5.06, 5.23] | 4.63e−7, 4.90 s | 1.32e−7, 4.90 s | 1.05 | 1.004, 0.99 |

The budget columns compare, per method, the candidate selected in the sweep and then re-timed: those candidates are **not** at equal error (all far below
the budgets, so every budget picks the same points). The equal-error comparison is the matched pair. In G0 and G2 every
matched pair is the *same tree* (same topology hash, same error) reached by both selectors, so its ratio measures only the
selection overhead and timing noise. This includes the 1.52 of G2 at 1e−5: two identical 232-node trees, native
5.58 s [3.52, 6.21] vs η=1 3.66 s [3.53, 6.21], ranges fully overlapping; G2 re-timings spread by 46–108 % of the median.
Distinct-tree matched pairs (G1, G3): t_nat/t_η=1 = 0.93 (G1), 0.92, 1.01, 0.99 (G3), with the collapse reaching the same
error with fewer nodes in G3 (96 vs 120, 120 vs 176, 352 vs 464) and 8 more in G1 (264 vs 256). The G1 pair and the G3 1e−5
pair sit at 1.04× and 1.01× the energy floor, so they are equal only within the numerical resolution. Full matched-pair
table (same-tree flag, error/floor, min–max times): `results/full/cross_summary.md`. Independent re-derivation of every
number in this section from the CSVs: `results/full/verification/`.

### Interpretation

* **Graph term.** η=1 and η=0 choose different families early on (first divergence at merge 0 or 1), but at every
  equal-size level the two arms have the same segment RMS and the same energy error; their cells differ at only 1–2 levels
  (G0, G2) and never measurably. The graph changes the order of the collapses, not the potential.
* **Greedy family collapse vs crop.** At equal retained coefficients the greedy norm-ordered collapse (shared by η=0 and
  η=1) gives a resolved lower segment RMS of V − V_ex (65 points between the centres) at 2–6 levels per geometry, all in the strongly
  compressed regime (≤ 300 nodes): from 1.1× (G3, 48 nodes, resolved because the threshold is absolute) and 1.9× (G1,
  112 nodes) to 12× (G2, 136 nodes) and 19× (G3, 224 nodes). Native crop is never resolved better. In total 13 of the 65
  equal-size levels: these are measured points along four curves (each including the unpruned and 8-root levels, 57
  non-trivial), not 65 independent replicates. This is an accuracy gain at equal representation cost, and it is **not**
  due to the graph. The resolution threshold is the segment-RMS floor of the unpruned tree; a convergence statement
  specific to the pruned trees (e.g. G3 at 224 nodes at a tighter Poisson precision) was not made.
* **Time at equal accuracy.** It does not turn into a speed-up. The time is dominated by the Poisson application, whose cost
  follows the output tree (552–736 nodes), nearly identical for all arms at the selected points. The ranking adds 0.3–0.5 s
  over crop's 0.03 s. t_nat/t_AMDI is 0.94–1.05 at the budget points (unequal errors) and 0.92–1.01 at the distinct-tree
  matched pairs (equal errors): within the timing dispersion or in favour of crop. The G0/G2 matched pairs are identical
  trees (above). At G1 and G3 the collapse arms reach a smaller error at the selected point (8.0e−7 → 2.7e−7 at G1,
  1.1e−5 → 4.6e−7 at G3) for the same time, but the energies of the selected candidates are all far below the budgets.

## Phase 3 (Coulomb indicator): decision

Rule: start only if two candidates of equal cost, from the same tree, give energy effects distinguishable by the
phase-1 precision check; helium first, then G0.

* Helium (`benchmarks/amdi_helium/results/divergence/`): all paired energy differences (η=1 vs η=0 at k=0,1,2,96,193,288
  and four quartile candidates at k=0) are 0 or ±1–2 ulp (≤ 8.9e−16 Ha): **not resolved**.
* G0, re-examined on the corrected seeded grid after the first reading of G1–G3 (`results/divergence_G0_corrected/`,
  `decision.md`). The input is the benchmark's: same routine, index-set hash `178a586c533a` equal to the full control row,
  N₀ and E bitwise equal. The η=0 path has 620 steps and 265 disagreements. Forks were made at k=1, 2 (sites equivalent
  under the input symmetry), 4, 156, 328 (different decisions) and 470 (input-symmetry-equivalent). Four quantile candidates at k=1 were frozen before any energy. Over all
  20 equal-cost pairs, |D| ≤ 4.4e−16 Ha (2 ulp) at both Poisson precisions. The deciding pair is k=156 η1−η0:
  D = −4.4e−16 Ha against a threshold of 3.7e−12 Ha. **Not resolved.** Without the roundoff term, four one-ulp pairs
  whose difference does not change on tightening would pass (see `decision.md`): the roundoff term is needed.
  The old check (`results/divergence_G0/`) used the pre-seed projection: 4840 nodes, the same tree minus 16 far-field
  families at scale −1, ‖Δρ‖ = 4.7e−30. It is kept for provenance and gave the same outcome; the title "frozen helium"
  of its `divergence.md` is a leftover of the generator.
* Symmetry labels use the group of the unpruned input and box and compare coordinates only ("input-symmetry-equivalent
  sites"; archived files say "symmetry-equivalent sites"). The invariance of the current, partly collapsed state is not
  tested. The group is passed explicitly to every run (`--symmetry`, default from the input).
* **Decision: phase 3 not started** (gate: at least one admissible pair with a resolved energy difference). The
  following observations are context only and do not decide the gate: with compatible grids the exact identity resolves differences
  of 4e−18 Ha (η pair) to 9e−15 Ha (quartiles) on helium, but no observable at the benchmark's precision does; and in a
  development run the guide-potential indicator c_R = |⟨V_g, δρ_R⟩| (V_g from the input cropped at 1e−3, Poisson 1e−3)
  was exactly zero for all 60 eligible families of the initial tree, because V_g has no detail at those scales, so the
  "Coulomb only" ranking would reduce to the geometric tie rule. The selectors are implemented and tested
  (`--phase3 on`; `test_coulomb_local_product_equals_full_dot`, `test_coulomb_local_product_positive_control`), not evaluated.

## Outputs

`results/{smoke,full}/`: `run_metadata.json` (environment, analytic checks, configuration), `locked_config.json`,
`summary.md`, `cross_summary.md`, `gaussians_summary.png/.pdf`, and per geometry `G*/`: `raw_sweep.csv/.json`
(every configuration), `same_size.csv`, `budgets.csv`, `final_timing.csv/.json`, `tables.md`, `metadata.json`
(validation, convergence, same-size targets, both collapse paths). `results/full/verification/`: independent re-derivation
of the tables from the CSVs (`verify_full.py`). `results/divergence_G0_corrected/`: phase-3 check on the seeded G0 grid
(`decision.md`, `provenance.json`, `candidates_frozen.json`, `paired_deltas.csv`); `results/divergence_G0/`: historical
pre-seed check. Incomplete passes: the identity-on-compatible-grid passes only (G0 k=0 old check; helium k=288), see
`decision.md`. The identity pass is now resumable: each state is saved in `identity_states/kNNNNN.json` with the
fingerprint of its input (reference energy, path, candidates, precisions), and the aggregate files are rebuilt from all
compatible stored states; the archived helium k=0 rows are imported on the next pass. Tests: `results/ctest_review.log`.
Logs: `results/*.log`.
