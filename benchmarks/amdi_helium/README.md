# Frozen-orbital helium: AMDI-guided pruning vs native crop

Question: for an already resolved helium RHF density `rho0 = 2|phi|^2`, does
AMDI-guided pruning reduce the cost of computing its Hartree energy at a given
absolute error, compared with VAMPyR's native `FunctionTree.crop`?

Scope: frozen-orbital helium Hartree benchmark of AMDI pruning against native VAMPyR crop.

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

## Code

| file | content |
|---|---|
| `src/vampyr/trees/amdi.h` | native bindings `vampyr3d.amdi`: `node_table`, `node_coefs`, `is_collapsible`, `collapse_families[_inplace]`, `storage` |
| `src/vampyr/amdi_graph.py` | block-magnitude graph, crossing-edge score `s_R`, greedy incremental ranking, full-rebuild oracle, explicit Laplacians |
| `src/vampyr/amdi_helium.py` | reference SCF, frozen density, convergence studies, three arms, matching, timing, plot; CLI |
| `src/vampyr/tests/test_amdi_3d.py` | tests (layout, analytic Coulomb, tree/charge, graph, end-to-end) |

The collapse is done in MRCPP: for each validated parent (non-generated
branch node whose 8 children are current end nodes) `FunctionNode::deleteChildren()`
is called, then the same bookkeeping as `FunctionTree::crop`
(`NodeAllocator::compress`, `resetEndNodeTable`, `calcSquareNorm`). MRCPP keeps
every node in compressed form (scaling block + 7 detail blocks, end nodes
included), so the parent already holds the children's scaling information and
the operation discards exactly the 8 children's detail blocks
(8 x 7 x 6^3 scalars): an orthogonal projection onto a nested space that keeps
all 8 root scaling blocks, hence the charge.

## Build (as used here)

The Anaconda base `libomp` is too old for Apple clang 17, so a conda-forge
environment following `environment.yml` is used:

```sh
conda create -n vampyr-amdi -c conda-forge --override-channels python=3.12 cmake cxx-compiler eigen ninja numpy pip pybind11 pytest scipy matplotlib llvm-openmp
conda activate vampyr-amdi
cmake -S. -Bbuild -GNinja -DCMAKE_BUILD_TYPE=Release -DPython_EXECUTABLE=$(which python)
cmake --build build
export PYTHONPATH=$PWD/build/lib/python3.12/site-packages
```

MRCPP is not found on the system, so the pinned dependency
`8ea7876d458d67a45dbc84c95bdfc9ed062ce677` is fetched and built
(`build/_deps/mrcpp-src`). The benchmark records the imported module path and
both git revisions in `metadata.json`.

## Commands

```sh
# tests (unit + quick end-to-end)
cd build/lib/python3.12/site-packages && OMP_NUM_THREADS=4 python -m pytest -v vampyr/tests/test_amdi_3d.py; cd -
# or through ctest
ctest --test-dir build -R amdi_3d --output-on-failure

# smoke run (~10 min on a 4-core laptop)
OMP_NUM_THREADS=4 python -m vampyr.amdi_helium --mode smoke --out benchmarks/amdi_helium/results/smoke

# full benchmark
OMP_NUM_THREADS=4 python -m vampyr.amdi_helium --mode full --out benchmarks/amdi_helium/results/full

# re-plot from raw data only
python -m vampyr.amdi_helium --plot-only --out benchmarks/amdi_helium/results/full
```

Preset entries can be overridden: `--set scf_prec=1e-6 --set eps_poisson=1e-7`.

## Outputs (per run directory)

* `raw_sweep.csv/.json` – every measured configuration (method, threshold or
  merge count, E, signed and absolute error, charge, N−N0, relative density and
  potential errors, projection loss two ways, nodes, leaves, independent
  coefficients, storage estimate, median/min/max of compression,
  Poisson+energy and total time, ranking overhead); `raw_sweep_partial.jsonl`
  is written as the sweep proceeds
* `final_timing.csv/.json` – interleaved, randomized re-timing of the selected
  configurations (warm-up + repeats), with negativity diagnostics in full mode
* `matched_budgets.csv/.md/.json` – common error ceiling per budget and the
  matched-achieved-error pairs
* `metadata.json` – configuration, environment (module path, VAMPyR and MRCPP
  revisions, threads, CPU), SCF history, density/charge record, convergence
  studies, numerical floor, supported budgets, Poisson recheck, topology
  comparison AMDI vs norm-only, identity check
* `paths.json` – the full deterministic collapse paths for η=1 and η=0
* `error_vs_runtime.png/.pdf` – |ΔE_H| vs total runtime (sweep and re-timed
  points), |ΔE_H| vs retained coefficients, potential vs density error

## Conventions

* `V_H = P((4π)ρ)`, `E_H = ½⟨ρ, V_H⟩`, `P = PoissonOperator(mra, eps)` (kernel 1/(4πr)).
* The SCF follows `docs/notebooks/helium_atom.ipynb` (order 5, box [−20,20]^3,
  8 roots at scale −4) with three documented changes: the orbital update is
  measured after normalization and with a consistent phase; convergence needs
  ||Δφ|| < prec, |ΔE| < prec/10 and |‖φ‖−1| < 1e−10; hitting `max_iter`
  invalidates the reference.
* `rho0` is built with an adaptive product (`vp.advanced.multiply`, prec
  `prod_prec`) on the union grid; `|N0 − 2| ≤ 1e−10` is required.
* Native arm: `rho0.deepCopy().crop(tol, abs_prec=True)`. `tol = 0` is the
  unpruned control and skips the call, because MRCPP's `split_check` never
  splits for `prec ≤ 0` and `crop(0)` would cut the tree to its roots.
* AMDI arm (η=1) and norm-only ablation (η=0): fresh copy → node table → graph →
  greedy ranking up to the checkpoint → native collapse; all inside the timed
  region. Ties: finer level first, then lexicographic translation.
* Timed region: fresh candidate, graph, all pruning to the checkpoint, Poisson
  application, energy contraction. Not timed: reference SCF, Poisson operator
  construction (common, recorded separately), truth comparisons, plotting, I/O.

## Results (full run, 2026-12-27)

Environment: Intel i5-8257U (4 cores), macOS 15, `OMP_NUM_THREADS=4`, conda-forge
clang, Release. Imported module: `build/lib/python3.12/site-packages/vampyr`
of this checkout (branch `amdi`, base `698091e`, uncommitted changes). MRCPP:
pinned FetchContent dependency `8ea7876d458d67a45dbc84c95bdfc9ed062ce677`
(reports 1.6.0-alpha), not a system install. Wall time 5275 s for the
benchmark, plus ~10 min for the memory measurement.

**Tests.** `ctest --output-on-failure` from `build/` before the commit: 26/26 passed
(`amdi_3d` 103 s, total 455 s; `results/ctest_commit.log`).

**Reference.** SCF prec 1e-5, 13 iterations, converged (‖Δφ‖ = 5.8e−7,
ΔE = 3.5e−7, |‖φ‖−1| = 1.6e−15), E_tot = −2.8616795741 Ha.
`rho0`: 3080 nodes, 8 roots, 4.66 M independent coefficients,
N0 − 2 = −1.2e−13 (no rescaling needed). E_ref = 2.051538139171 Ha = 2·J11 exactly.
Changes of E_ref: Poisson 1e−6→1e−7: 5.3e−9; product 1e−7→1e−8: 8e−13;
orbital prec 1e−5→1e−6: −5.7e−7; box [−20,20]³→[−32,32]³: +2.2e−7.
Floor 5.7e−7 Ha → all budgets 1e−3, 1e−4, 1e−5 supported. Poisson recheck at
1e−7 on compressed cases: error changes ≤ 6.6e−9.

**Charge.** Every measured candidate has N − N0 = 0 exactly (root scaling
blocks are never touched by either method).

**Common error ceiling / matched errors** (`results/full/matched_budgets.md`, re-timed medians of 5 interleaved repeats):

| budget | native (tol, |ΔE|, t) | AMDI η=1 (merges, |ΔE|, t) | norm-only η=0 | t_nat/t_AMDI |
|---|---|---|---|---|
| 1e−3, 1e−4, 1e−5 | 0.0182, 2.96e−6, 5.76 s | 360, 2.96e−6, 5.94 s | 359, 2.79e−6, 5.96 s | 0.97 |
| matched @1e−3 | 0.0464, 6.18e−4, 10.32 s | 368, 6.18e−4, 10.44 s | | 0.99 |
| unpruned | 0, 0, 7.47 s | | | |

* At every node count reached by both methods (8, 72, 136, 200, 264, 328, 392
  nodes) native crop and AMDI give the **same tree** (identical energies to
  all digits, identical node and coefficient counts). Matched pairs therefore
  have error ratio 1.000; the speed ratio 0.97–0.99 is the AMDI ranking
  overhead (~0.13 s of graph + ranking vs 0.015 s for crop).
* η=1 and η=0 diverge from the first merge and differ in the middle of the path
  (Jaccard 0.33 at 96 merges), but coincide again in the last ~100 merges,
  where energy errors are measurable; their errors differ only at 104 and 168
  nodes, by < 3 %. The graph changed the topology, not the outcome.
* Pruning reduces the end-to-end time from 7.47 s to 5.76 s (−23 %) for 15×
  fewer coefficients. The Poisson application dominates and its cost is set
  mostly by the adaptive output tree: pruning further (136 nodes, 6e−4 Ha)
  makes it *slower* (10.3 s; V needs 584 instead of 392 nodes), so time is not
  monotone in compression and the fastest qualifying point at every budget is
  the 200-node tree.
* Energy errors are much smaller than the projection loss suggests (2.96e−6 Ha
  at 15× compression): the discarded detail is orthogonal to the retained
  space, so the first-order term ⟨δρ, V⟩ only sees the part of V not
  represented on the pruned tree.

**Memory** (`results/full/memory.md`, measured peak RSS increments above the
setup baseline of 139 MiB, fresh process per measurement, median of 3):

| config | candidate nodes | V nodes | peak after candidate | peak incl. Poisson |
|---|---|---|---|---|
| unpruned | 3080 | 392 | +42.3 MiB | +256.0 MiB |
| native 0.0182 (2.96e−6 Ha) | 200 | 392 | +42.2 MiB | +217.0 MiB |
| AMDI 360 (2.96e−6 Ha) | 200 | 392 | +45.2 MiB | +219.1 MiB |
| native 0.0464 (6.18e−4 Ha) | 136 | 584 | +42.3 MiB | +239.0 MiB |
| AMDI 368 (6.18e−4 Ha) | 136 | 584 | +45.2 MiB | +241.2 MiB |

Pruning lowers the measured peak by ~39 MiB (−15 %). At equal error AMDI does
not use less memory than native crop: it builds the same tree and adds ~2–3 MiB
for the node table and graph. The peak while building the candidate is the same
for all configurations because both methods prune a full deep copy of `rho0`.
A real RAM saving would need pruning without materialising that copy, which is
a change to the operation shared by both methods, not a property of the ranking.

**Conclusion.** For this frozen helium density, AMDI-guided pruning does not
reduce the cost of the Hartree energy compared with native crop at any of the
budgets 1e−3, 1e−4, 1e−5 Ha. Native crop is marginally faster (by the ranking
overhead) and reaches the same trees. The graph term changes the collapse order
but not the trees that matter for the energy, and gives no time or memory advantage.

## Follow-up: first divergent collapse choices

Phase 1 of the follow-up study. Code: `src/vampyr/amdi_divergence.py`,
tests `src/vampyr/tests/test_amdi_extensions.py`. Output: `results/divergence/`
(`divergence.md`, `alternatives.csv` one row per alternative per common state,
`paired_deltas.csv`, `identity_on_grid.csv`, `identity_pairs.csv`, `states.json`, `metadata.json`).

```sh
python -m vampyr.amdi_divergence --ref benchmarks/amdi_helium/results/full --out benchmarks/amdi_helium/results/divergence
python -m vampyr.amdi_divergence --identity-pass --states 0 --ref benchmarks/amdi_helium/results/full --out benchmarks/amdi_helium/results/divergence
```

* `rho0.tree` reloaded: N0−2 = −1.17e−13, 3080 nodes, E_ref = 2.051538139171 identical to the archive (difference 0).
* The instrumented selector rescored every eligible family at every state of the η=0 path (384 states);
  it reproduces the archived η=0 path exactly. Same state and scores give the same choice for five random
  enumeration orders of the node table (small test tree, 25 steps).
* η=0 and η=1 choose differently in 257 of 384 states (agreement intervals in `metadata.json`).
  The first three disagreements (k=0,1,2) are different decisions: η=0 picks one of the symmetry-equivalent
  scale-4 families with p2 = 4.5e−20, η=1 the scale-3 family (3,1,−1,−1) with p2 = 3.2e−18.
  The first disagreement after 25 % (k=96) is a different decision; after 50 % (k=193) and 75 % (k=288)
  the two parents are O_h images of each other with tied p2: sites equivalent under the symmetry of the input
  (coordinates only; the invariance of the partly collapsed state is not tested).
* Each fork removes the same 12 096 independent coefficients; the charge is unchanged (N−2 = −1.2e−13).
* Energy observable (benchmark convention, `P((4π)ρ)`, eps 1e−6 and 1e−7): every E_m − E_T and every paired
  difference is 0 or ±1–2 ulp (4.4e−16 Ha); ‖V_m − V_T‖ ≤ 7.5e−15. **No paired difference is resolved**,
  including the distinct candidates at the quartiles of the η=0 ranking (fixed before computing energies).
* Why: δρ is a pure fine-scale detail; the adaptive outputs `P(4πT)` and `P(4πδρ)` are coarser than the nodes
  where δρ lives, so ⟨V_T,δρ⟩ and ⟨δρ,Kδρ⟩ evaluated on them are roundoff of the subtraction (~1e−19) and exactly 0.
  Evaluated with the output grid seeded by the input grid (compatible bases), the identity
  ΔE = ⟨V_T,δρ⟩ + ½⟨δρ,Kδρ⟩ is stable on tightening: at k=0, ΔE(η=1) − ΔE(η=0) = −4.3e−18 Ha
  (change −2.3e−20), quartile candidates up to −8.8e−15 Ha. These are real but 10 orders of magnitude below
  the smallest budget and below one ulp of E_H itself. (The identity pass at k=288 was stopped after 15 min;
  only k=0 is reported. The pass is now resumable state by state: a later `--identity-pass --states 288` keeps the
  k=0 rows, imported into `identity_states/`; see `benchmarks/amdi_gaussians/README.md`.)
* Classification: the graph changes the order of the choices and, early on, the cells chosen; there is no
  measurable electrostatic difference in the benchmark observable; late disagreements are input-symmetry-equivalent sites.
