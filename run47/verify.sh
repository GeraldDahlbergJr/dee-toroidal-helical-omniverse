set -eu
sha256sum --quiet -c run45/run43.sha256 run45/run44.sha256 run45/results.sha256 run46/SHA256SUMS run47/SHA256SUMS
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
ln -s "$PWD"/{reproduce,run45,run46} "$tmp/"
mkdir "$tmp/run47"
ln -s "$PWD"/run47/{audit.py,fields} "$tmp/run47/"
(cd "$tmp" && OPENBLAS_NUM_THREADS=1 python run47/audit.py)
cmp "$tmp/run47/results.json" run47/results.json
