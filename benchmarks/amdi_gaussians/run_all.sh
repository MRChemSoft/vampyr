#!/usr/bin/env bash
# Phase 1 (helium bifurcations) and then the two-Gaussian benchmark (run_gaussians.sh), from the repository root.
#
# Prerequisite for phase 1: the frozen helium density of the full helium run, which git does not track:
#   benchmarks/amdi_helium/results/full/{rho0.tree,metadata.json,paths.json}
# It is written by   python -m vampyr.amdi_helium --mode full --out benchmarks/amdi_helium/results/full
# (benchmarks/amdi_helium/run_all.sh); amdi_divergence checks it against the archived reference
# (node counts, N0, E_ref) before measuring. Without it, run benchmarks/amdi_gaussians/run_gaussians.sh alone.
#
# Outputs go to new directories (HEL_OUT, RUN); the published results are not overwritten.
set -euo pipefail
cd "$(dirname "$0")/../.."
export PYTHONPATH="$PWD/build/lib/python3.12/site-packages${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
H=benchmarks/amdi_helium/results
STAMP=$(date -u +%Y%m%dT%H%M%SZ)
HEL_OUT="${HEL_OUT:-$H/runs/$STAMP/divergence}"
for f in rho0.tree metadata.json paths.json; do
  if [ ! -f "$H/full/$f" ]; then
    echo "missing $H/full/$f: generate it with" >&2
    echo "  python -m vampyr.amdi_helium --mode full --out $H/full   (benchmarks/amdi_helium/run_all.sh)" >&2
    echo "or run benchmarks/amdi_gaussians/run_gaussians.sh for the two-Gaussian part alone" >&2
    exit 1
  fi
done
if [ -e "$HEL_OUT" ]; then echo "$HEL_OUT exists; choose a new HEL_OUT=..." >&2; exit 1; fi
mkdir -p "$HEL_OUT"
python -m vampyr.amdi_divergence --ref $H/full --out "$HEL_OUT" 2>&1 | tee "$HEL_OUT.log"
# identity on compatible grids: resumable, one state per invocation is fine (results accumulate in $HEL_OUT/identity_states)
python -m vampyr.amdi_divergence --identity-pass --states 0 --ref $H/full --out "$HEL_OUT" 2>&1 | tee "$HEL_OUT.identity.log"
RUN="${RUN:-benchmarks/amdi_gaussians/results/runs/$STAMP}" benchmarks/amdi_gaussians/run_gaussians.sh
