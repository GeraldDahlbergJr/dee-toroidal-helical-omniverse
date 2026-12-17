"""Test whether changed boundary data affected interior vector fields."""
import numpy as np
from pathlib import Path
for n in (8,16,32):
    def vector(case):
        with np.load(Path('run46/fields')/f'{case}-{n}'/'fields.npz') as z:
            return z['W_cartesian'][:,1:-1]
    for c,ref in [('vector','control'),('mixed','radial'),('coupled','vector')]:
        difference=abs(vector(c)-vector(ref))
        print(n,c,ref,'max',difference.max(),'rms',np.sqrt(np.mean(difference**2)))
