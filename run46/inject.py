import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'run44'))
import solve

base=solve.variant
def variant(case):
    source=base('radial' if case in ('radial','mixed') else 'control')
    def patch(key,value):
        nonlocal source
        assert source.count(key)==1
        source=source.replace(key,value)
    if case in ('vector','mixed','coupled'):
        patch('n=len(self.idx)', '''lift=np.zeros((3,self.size))
        planes=lift.reshape((3,)+self.shape)
        planes[:,0]=1e-6
        planes[:,-1]=-1e-6
        # Constant on each plane, so angular stabilization of the lift vanishes.
        tensor=self.longitudinal(lift)
        div=np.array([sum(self.grad[j]@tensor[i,j] for j in range(3)) for i in range(3)])
        rhs-=div[:,self.idx].ravel()
        n=len(self.idx)''')
        patch('return w\n','return w+lift\n')
    if case=='coupled':
        patch('u=np.ones(self.size)','''u=np.ones(self.size)
        u.reshape(self.shape)[0]+=1e-6
        u.reshape(self.shape)[-1]-=1e-6''')
    return source

if __name__=='__main__':
    case,n,dest=sys.argv[1:]
    solve.variant=variant
    solve.run(case,int(n),Path(dest))
