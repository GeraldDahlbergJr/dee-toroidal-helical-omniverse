set -eux
sha256sum --quiet -c run45/run43.sha256 -c run45/run44.sha256 -c run45/results.sha256
git diff --exit-code 33cae5b -- . ':(exclude)run46'
cmp run45/results/data.json /tmp/new45/data.json
python run45/verify.py /tmp/new45 /tmp/new45/data.json
python - <<'PY'
from pathlib import Path
import numpy as np, json, hashlib, sys
sys.path.insert(0,'run46')
from inject import variant
for n in (8,16,32):
 for c in ('control','radial','mixed','vector','coupled'):
    p=Path('run46/fields')/f'{c}-{n}'
    meta=json.loads((p/'solve.json').read_text())
    assert meta['solver_sha256']==hashlib.sha256(variant(c).encode()).hexdigest()
    with np.load(p/f"checkpoint_{n}_{meta['iterations']-1}.npz") as cp,np.load(p/'fields.npz') as z:
        assert cp['Hmax']<1e-9 and cp['change']<1e-12
        for k in z.files:assert np.array_equal(cp[k].ravel(),z[k].ravel())
    if c in ('control','radial'):
        base='control' if c=='control' else 'plus'
        assert (p/'fields.npz').read_bytes()==Path(f'/tmp/new45/{base}-{n}/fields.npz').read_bytes()
    print(p,'verified')
PY
