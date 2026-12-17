set -eu
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
mkdir run47/fields
for n in 8 16 32; do
 python run47/fresh.py inner "$n" >run47/fields/inner-$n.log 2>&1 &
 pid=$!
 python run47/fresh.py negative "$n" >run47/fields/negative-$n.log 2>&1 || echo failed-negative-$n
 wait "$pid" || echo failed-inner-$n
done
