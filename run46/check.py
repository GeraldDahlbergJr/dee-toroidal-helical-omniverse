"""Independent field analysis. Run from repository root."""
import json,sys,hashlib,traceback
from pathlib import Path
import numpy as np
sys.path[:0]=['run45','reproduce']
import boundary
from diagnose_toroidal_boundary_convergence import Audit

root=Path('run46')
rows={}
fail=[]
orders=[]
pairs=[]
counts=dict(TP=0,TN=0,FP=0,FN=0)

def correction(v,a):
    # Apply second differences twice, independently of matrix assembly.
    def second(x,k):
        return np.roll(x,1,k)+np.roll(x,-1,k)-2*x
    return .25*sum(second(second(v,k),k)/scale**2
                   for k,scale in [(-2,a.dt*a.r),(-1,a.dp*a.q)])

def analyze(c,n):
    key=f'{c}-{n}'
    path=root/'fields'/key
    meta=json.loads((path/'solve.json').read_text())
    file=path/'fields.npz'
    assert hashlib.sha256(file.read_bytes()).hexdigest()==meta['sha256']
    if not meta['gmres'] or any(g['info'] for g in meta['gmres']):
        fail.append(key+' GMRES')
    with np.load(file) as z:
        u,w=z['psi'],z['W_cartesian']
    channels=boundary.inspect(u,w,n)
    for ch,d in channels.items():
        side,name=ch.split('.')
        expected=c=='coupled' or (c in ('vector','mixed') and name!='psi')
        counts[('T' if d['alarm']==expected else 'F')+('P' if d['alarm'] else 'N')]+=1
        i=0 if side=='inner' else -1
        v=u[i]-1 if name=='psi' else w['xyz'.index(name[-1]),i]
        target=(1e-6 if i==0 else -1e-6) if expected else 0
        d['target_error']=float(np.max(abs(v-target)))
        if expected!=d['alarm'] or d['target_error']>1e-12:
            fail.append(key+' '+ch)
    a=Audit(u.shape)
    H=a.flux_hamiltonian(u,w)
    Hs=H+8*u**-5*correction(u,a)
    M=a.momentum(u,w,2)-u**-10*correction(w,a)
    h,hs,m=[float(np.max(abs(x[...,1:-1,:,:]))) for x in (H,Hs,M)]
    radial=c in ('mixed','radial')
    if not (h>1e-8 if radial else h<1e-8):fail.append(key+' H')
    if not m<1e-8:fail.append(key+' M')
    summary=a.summarize(u,w)
    rms={side+'_'+label:summary[side+'_boundary_band'][metric]['volume_weighted_rms']
         for side in ['inner','outer'] for label,metric in
         [('H','independent_flux_H'),('M2','independent_tensor_M_order2')]}
    rows[key]=dict(H=h,H_stabilized=hs,M_stabilized=m,rms=rms,channels=channels)

for n in (8,16,32):
    for c in ('control','radial','vector','mixed','coupled'):
        try:analyze(c,n)
        except Exception:fail.append(f'{c}-{n} '+traceback.format_exc())
        if n>8 and all(f'{c}-{i}' in rows for i in (n,n//2)):
            for metric,v in rows[f'{c}-{n}']['rms'].items():
                p=float(np.log2(rows[f'{c}-{n//2}']['rms'][metric]/v))
                orders.append(dict(case=c,n=n,metric=metric,order=p,passed=p>=1.5))
                if c=='control' and not p>=1.5:fail.append(str(orders[-1]))
    if all(f'{c}-{n}' in rows for c in ('mixed','radial')):
        for metric,v in rows[f'mixed-{n}']['rms'].items():
            ref=rows[f'radial-{n}']['rms'][metric]
            pairs.append(dict(n=n,metric=metric,radial=ref,mixed=v,reduction_pct=100*(1-v/ref)))
(root/'results.json').write_text(json.dumps(dict(numerical_failures=fail,counts=counts,
    cancellation=pairs,orders=orders,fields=rows),indent=2,allow_nan=False)+'\n')
print(fail,counts)
