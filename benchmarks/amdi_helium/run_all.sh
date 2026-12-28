#!/usr/bin/env bash
# Runs the smoke and the full benchmark from the repository root with the built module.
set -euo pipefail
cd "$(dirname "$0")/../.."
export PYTHONPATH="$PWD/build/lib/python3.12/site-packages${PYTHONPATH:+:$PYTHONPATH}"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
python -c "import vampyr, sys; print('vampyr from', vampyr.__file__)"
python -m vampyr.amdi_helium --mode smoke --out benchmarks/amdi_helium/results/smoke 2>&1 | tee benchmarks/amdi_helium/results/smoke.log
python -m vampyr.amdi_helium --mode full --out benchmarks/amdi_helium/results/full 2>&1 | tee benchmarks/amdi_helium/results/full.log
