"""M36. Synthetic, fixed two-qubit Pauli readouts and calibrated swaps."""
import json,sys
from pathlib import Path
from math import sqrt,log,ceil
import numpy as np

I=np.eye(2)
P={'I':I,'X':np.array([[0,1],[1,0]]),'Y':np.array([[0,-1j],[1j,0]]),'Z':np.diag([1,-1])}
ops={a+b:np.kron(P[a],P[b]) for a in P for b in P if a+b!='II'}

def state(v):
    return (np.eye(4)+sum(z*ops[k] for k,z in v.items()))/4

def diff(a,b):
    return np.array([(np.trace(M@(a-b))).real for M in ops.values()])

def swap_bound(n,q):
    # identical n per type. Ideal independent product copies only.
    if type(n)!=int or n<=0 or len(q)!=3 or not all(0<=v<=1 for v in q):
        raise ValueError
    est=4*q[2]-2*q[0]-2*q[1]
    return sqrt(max(0,est+sqrt(12*log(4000)/n)))

def cost(d):
    if not 0<d<1:
        raise ValueError
    return dict(swap_pairs=3*ceil(12*log(4000)/d**4),
                full_slots=30*ceil(15*log(120000)/d**2),
                zz_slots=2*ceil(log(8000)/d**2))

def audit(n,table,span,bridge,mode):
    if mode not in ('full','ZZ') or type(n)!=int or n<=0 or not 0<=span<=2 or not 0<=bridge<=1:
        raise ValueError
    keys=list(ops) if mode=='full' else ['ZZ']
    if set(table)!=set(keys):
        raise ValueError
    r=2*sqrt(log(8000*len(keys))/n)
    limits=[]
    for key in keys:
        pair=table[key]
        if len(pair)!=2 or any(len(row)!=3 or any(type(x)!=int or x<0 for x in row) or sum(row)!=n for row in pair):
            raise ValueError
        (a,_,u),(b,_,v)=pair
        limits.append(min(2,r+2*max(abs(a-b-v),abs(a+u-b))/n))
    local=min(1,float(np.linalg.norm(limits))/2)
    return dict(radius=r,local=local,ordinary=min(1,local+span+bridge))

def example(mode='full',missing=0):
    n=100000000
    table={k:[[n//2,n//2,0],[n//2,n//2,0]] for k in ops if mode=='full' or k=='ZZ'}
    table['ZZ'][0]=[n//2,n//2-missing,missing]
    return dict(n=n,table=table,span=.0002,bridge=.0003,mode=mode)

def correlated():
    # Classical mixtures of orthogonal ordered basis pairs.
    s=np.eye(16).reshape(4,4,16).swapaxes(0,1).reshape(16,16)
    cells=[[(0,1),(1,0)],[(2,3),(3,2)],[(0,2),(1,3)]]
    qs=[]
    for cell in cells:
        joint=sum(np.diag(np.eye(16)[4*i+j]) for i,j in cell)/2
        qs.append(float(np.trace((np.eye(16)-s)@joint)/2))
    return dict(q=qs,naive=4*qs[2]-2*qs[0]-2*qs[1],
                actual=float(np.linalg.norm(np.diag([.5,.5,-.5,-.5]),ord="nuc")/2))

def run():
    rng=np.random.default_rng(223600)
    errs=[]
    for _ in range(500):
        x,y=rng.normal(size=(2,4,4))+1j*rng.normal(size=(2,4,4))
        a,b=[z@z.conj().T/np.linalg.norm(z)**2 for z in (x,y)]
        errs.append(float(np.linalg.norm(a-b,ord='nuc')/2-np.linalg.norm(diff(a,b))/2))
    a,b=state({'ZZ':.005}),state({'ZZ':-.005})
    qs=[float((1-np.trace(x@y).real)/2) for x,y in [(a,a),(b,b),(a,b)]]
    best=.002650824417100859-.0005
    return {'v15.88':dict(q=.375,D=0.,single_cap=2*sqrt(.375*.625)),
            'v15.89':dict(q=qs,hs2=4*qs[2]-2*qs[0]-2*qs[1],D=float(np.linalg.norm(a-b,ord='nuc')/2)),
            'v15.90':dict(equal=swap_bound(100000000,[.375]*3),mixed=swap_bound(100000000,qs)),
            'v15.91':dict(worst=max(errs),example=float(np.linalg.norm(diff(a,b))/2)),
            'v15.92':dict(invisible=float(max(abs(diff(a,b)[:-1]))),ZZ=float(diff(a,b)[-1])),
            'v15.93':audit(**example()),
            'v15.94':[audit(**example('ZZ',u)) for u in [0,10000,200000]],
            'v15.95':dict(budget=best,**cost(best)),
            'v15.96':dict(ZZ=float(np.trace(ops['ZZ']@state({'XX':1})).real),
                          XX=float(np.trace(ops['XX']@state({'XX':1})).real),opposite=-1),
            'v15.97':dict(full_margin=best-audit(**example())['local'],
                          zz_margin=best-audit(**example('ZZ'))['local'],
                          correlated=correlated())}
if __name__=='__main__':
    print(json.dumps(run() if len(sys.argv)==1 else audit(**json.loads(Path(sys.argv[1]).read_text())),indent=2,allow_nan=False))
