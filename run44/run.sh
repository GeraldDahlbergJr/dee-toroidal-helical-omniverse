#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/.."
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=${1:?provide a fresh output directory relative to repository root}
mkdir "$out"
run_cases() {
  for n in 8 16 32 64; do
    for case in "$@"; do
      dest="$out/$case-$n"
      python run44/solve.py "$case" "$n" "$dest" > "$dest.log" 2>&1 || echo "FAILED $dest"
      echo "finished $dest"
    done
  done
}
run_cases control inner &
pid=$!
run_cases outer radial
wait "$pid"
python run44/audit.py "$out"
