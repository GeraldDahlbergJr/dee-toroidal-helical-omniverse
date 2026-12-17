set -eu
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir run46/fields
for n in 8 16 32; do
 for c in control radial vector mixed coupled; do
  echo "$c $n"
  python run46/inject.py "$c" "$n" "run46/fields/$c-$n" || echo FAILED
 done
done
