set -e
sha256sum --quiet -c run45/results.sha256
python run45/test_boundary.py
unzip -q run45/results/solves.zip -d /tmp/new45
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
python run45/measure.py /tmp/new45 /tmp/new45/data.json
python run45/score.py /tmp/new45/data.json
python run45/verify.py /tmp/new45 /tmp/new45/data.json
cmp run45/results/data.json /tmp/new45/data.json
