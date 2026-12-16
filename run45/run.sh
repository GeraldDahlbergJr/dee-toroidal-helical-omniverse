#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/.."
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
sha256sum --quiet -c run45/run43.sha256
sha256sum --quiet -c run45/run44.sha256
out=${1:?fresh directory}
mkdir "$out"
{
 git rev-parse HEAD
 uname -a
 lscpu
 cat /sys/fs/cgroup/{cpu.max,memory.max}
 python -VV
 python -c 'import numpy,scipy;print(numpy.__version__,scipy.__version__);numpy.show_config()'
} > "$out/environment.txt"
batch() {
 for case in "$@"; do
  for n in 8 16 32 64; do
   dest="$out/$case-$n"
   python run45/fresh.py "$case" "$n" "$dest" > "$dest.log" 2>&1 || echo "ERROR $dest"
   echo "finished $dest"
  done
 done
}
batch control minus smallminus &
pid=$!
batch plus smallplus coupled
wait "$pid"
sha256sum --quiet -c run45/run43.sha256
sha256sum --quiet -c run45/run44.sha256
