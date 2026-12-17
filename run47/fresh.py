import sys
from pathlib import Path
sys.path.insert(0,'run46')
import inject
def variant(case):
    if case=='inner':
        return inject.base('inner')
    assert case=='negative'
    src=inject.variant('mixed')
    assert src.count('1.01*v')==1
    return src.replace('1.01*v','0.99*v')
inject.solve.variant=variant
c,n=sys.argv[1:]
inject.solve.run(c,int(n),Path('run47/fields')/f'{c}-{n}')
