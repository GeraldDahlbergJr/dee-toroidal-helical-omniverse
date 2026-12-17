import sys,json,zipfile,io,hashlib,traceback
from pathlib import Path
import numpy as np
sys.path[:0]=['run45','reproduce']
import boundary
from diagnose_toroidal_boundary_convergence import Audit

out=Path('run47')
archive=zipfile.ZipFile('run45/results/solves.zip')
rows={}
fail=[]
tests={}
probes=[]
pairs=[]
def gate(ok,msg):
    if not ok:fail.append(msg)

def peak(x):return float(np.max(abs(x)))

def C(x,a):
    n=x.shape[-1]
    symbol=16*np.sin(np.pi*np.fft.rfftfreq(n))**4
    def term(k,scale):
        f=np.fft.rfft(x,axis=k)
        shape=[1]*x.ndim
        shape[k]=len(symbol)
        return np.fft.irfft(f*symbol.reshape(shape),axis=k)/(4*(a.dt*scale)**2)
    return term(-2,a.r)+term(-1,a.q)

def reference(u,a):
    v=u.astype(np.longdouble)-1
    def stencil(k,s):
        d=sum(w*np.roll(v,j,k) for j,w in enumerate([1,-4,6,-4,1],-2))
        return d/(4*(np.longdouble(a.dt)*s.astype(np.longdouble))**2)
    return 8*u.astype(np.longdouble)**-5*(stencil(1,a.r)+stencil(2,a.q))

def residual(u,w,a):
    raw=a.flux_hamiltonian(u,w)
    delta=8*u**-5*C(u-1,a)
    m=a.momentum(u,w,2)-u**-10*C(w,a)
    return raw,delta,m

def analyze(run,c,n,a):
    key=f'{run}-{c}-{n}'
    p=Path(f'run{run}/fields/{c}-{n}')
    data=archive.read(f'{c}-{n}/fields.npz') if run==45 else (p/'fields.npz').read_bytes()
    digest=hashlib.sha256(data).hexdigest()
    if run==47:
        meta=json.loads((p/'solve.json').read_text())
        with np.load(p/f"checkpoint_{n}_{meta['iterations']-1}.npz") as cp:
            gate(meta['sha256']==digest and meta['gmres'] and all(g['info']==0 for g in meta['gmres'])
                 and cp['Hmax']<1e-9 and cp['change']<1e-12,key+' solve')
    with np.load(io.BytesIO(data)) as z:
        u,w=z['psi'],z['W_cartesian']
    channels=boundary.inspect(u,w,n)
    vector=c in ('mixed','negative') or (run==46 and c in ('vector','coupled'))
    radial=c in ('mixed','negative','radial','plus','minus','smallplus','smallminus') or (run==45 and c=='coupled')
    expected={k for k in channels if (vector and not k.endswith('psi')) or
              (c=='coupled' and k.endswith('psi')) or (c=='inner' and k=='inner.psi')}
    detected={k for k,d in channels.items() if d['alarm']}
    raw,d,m=residual(u,w,a)
    h=raw+d
    err=peak(d-reference(u,a))
    H=peak(h[1:-1])
    M=peak(m[:,1:-1])
    gate(expected==detected,key+' channels')
    gate(np.isfinite(H) and (H>1e-8)==radial,key+' H')
    gate(M<=1e-8,key+' M')
    gate(err<=1e-9,key+' extended')
    combined=bool(detected) or H>1e-8
    gate(combined==bool(expected or radial),key+' combined')
    rms={}
    for side,mask in [('inner',a.r<=.10+1e-12),('outer',a.r>=.20-1e-12)]:
        mask[[0,-1]]=False
        for label,v in [('raw',raw),('H',h),('M',m)]:
            rms[side+'_'+label]=a.norms(v,u,np.broadcast_to(mask,u.shape))['volume_weighted_rms']
    uq,wq=[x.astype('f').astype('d') for x in (u,w)]
    rq,dq,mq=residual(uq,wq,a)
    rows[key]=dict(n=n,sha256=digest,radial=radial,expected=sorted(expected),detected=sorted(detected),
        H=H,M=M,raw=peak(raw[1:-1]),reverse=peak((raw-d)[1:-1]),delta=peak(d[1:-1]),
        disagreement=err,combined=combined,rms=rms,H32=peak((rq+dq)[1:-1]),M32=peak(mq[:,1:-1]),
        boundary32=any(x['alarm'] for x in boundary.inspect(uq,wq,n).values()))
    if run==45 and c=='control':
        for e in [1e-14,1e-12,1e-10]:
            v=u.copy()
            v[-1]+=e
            b=boundary.inspect(v,w,n)['outer.psi']
            hh=peak((a.flux_hamiltonian(v,w)+8*v**-5*C(v-1,a))[1:-1])
            probes.append(dict(n=n,shift=e,stored=b['maximum'],direct=b['alarm'],H=hh,combined=b['alarm'] or hh>1e-8))

for n in (8,16,32,64):
    a=Audit((n+1,n,n))
    x,y=np.cos(2*a.t),np.sin(3*a.p)
    exact=4*(np.sin(a.dt)**4*x/a.r**2+np.sin(1.5*a.dt)**4*y/a.q**2)/a.dt**2
    tests[n]=[peak(C(np.ones(a.shape),a)),peak(C(np.broadcast_to(x+y,a.shape),a)-exact)]
    gate(max(tests[n])<=1e-9,f'modes {n}')
    for run,cases in [(45,'control plus minus smallplus smallminus coupled'),(46,'control radial vector mixed coupled'),(47,'inner negative')]:
        if n==64 and run!=45:continue
        for c in cases.split():
            try:analyze(run,c,n,a)
            except Exception:fail.append(f'{run}-{c}-{n} '+traceback.format_exc())
    if n!=64:
        for mix,ref in [('46-mixed','46-radial'),('47-negative','45-minus')]:
            if not all(f'{k}-{n}' in rows for k in [mix,ref]):continue
            for metric,v in rows[f'{mix}-{n}']['rms'].items():
                r=rows[f'{ref}-{n}']['rms'][metric]
                pairs.append(dict(n=n,mix=mix,ref=ref,metric=metric,reduction_pct=100*(1-v/r)))
    print(n,tests[n],len(rows),len(fail),flush=True)

def score(test,truth):
    counts=dict(TP=0,TN=0,FP=0,FN=0)
    for r in rows.values():
        alarm=bool(test(r))
        counts[('T' if alarm==bool(truth(r)) else 'F')+('P' if alarm else 'N')]+=1
    return counts
scores={k:score(lambda r:r[k]>1e-8,lambda r:r['radial']) for k in ['H','raw','reverse','H32']}
any_fault=lambda r:r['expected'] or r['radial']
scores.update(direct=score(lambda r:r['detected'],lambda r:r['expected']),
              direct32=score(lambda r:r['boundary32'],lambda r:r['expected']),
              H_any=score(lambda r:r['H']>1e-8,any_fault),combined=score(lambda r:r['combined'],any_fault))
gate(len(rows)==45,'missing cases')
result=dict(status='FAIL' if fail else 'PASS',failures=fail,scores=scores,tests=tests,
            extended_bits=np.finfo(np.longdouble).nmant+1,rows=rows,probes=probes,pairs=pairs)
(out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
print(scores,fail[:1])
