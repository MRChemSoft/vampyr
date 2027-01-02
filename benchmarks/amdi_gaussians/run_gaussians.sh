#!/usr/bin/env bash
# Two-Gaussian benchmark on its own (no helium prerequisite), from a clean clone with the module built in build/.
# Writes a NEW run directory (published results under results/full, results/smoke are never overwritten):
#   RUN=benchmarks/amdi_gaussians/results/runs/<UTC time>   (override with RUN=...)
# Steps: phase-3 energy check on G0, smoke, full, independent CSV verification of the full run.
set -euo pipefail
cd "$(dirname "$0")/../.."
export PYTHONPATH="$PWD/build/lib/python3.12/site-packages${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
RUN="${RUN:-benchmarks/amdi_gaussians/results/runs/$(date -u +%Y%m%dT%H%M%SZ)}"
if [ -e "$RUN" ]; then echo "run directory $RUN exists; choose a new RUN=..." >&2; exit 1; fi
mkdir -p "$RUN"
python -c "import vampyr; print('vampyr from', vampyr.__file__)"
python -m vampyr.amdi_divergence --gaussian G0 --out "$RUN/divergence_G0" 2>&1 | tee "$RUN/divergence_G0.log"
python -m vampyr.amdi_gaussians --mode smoke --out "$RUN/smoke" 2>&1 | tee "$RUN/smoke.log"
python -m vampyr.amdi_gaussians --mode full --out "$RUN/full" 2>&1 | tee "$RUN/full.log"
python benchmarks/amdi_gaussians/verify_full.py "$RUN/full" "$RUN/full/verification"
echo "done: $RUN"
