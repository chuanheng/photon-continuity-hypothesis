"""M35. Aggregate counts require prior pair ID and roster checks."""
import json,sys
from pathlib import Path
from math import sqrt
import numpy as np
from scipy.stats import beta

def swap(i):
    a=np.arange(16).reshape(2,2,2,2).swapaxes(i,i+2).ravel()
    return np.eye(16)[a]

def outcomes(v):
    A,B=swap(0),swap(1)
    I=np.eye(16)
    return [float(np.vdot(v,(I+i*A)@(I+j*B)@v).real/4) for i in [1,-1] for j in [1,-1]]

def frechet(a,b):
    if not (0<=a<=1 and 0<=b<=1):
        raise ValueError
    return [abs(a-b),min(a+b,2-a-b)]

def upper(n,k):
    if type(n)!=int or type(k)!=int or n<=0 or not 0<=k<=n:
        raise ValueError
    return 1. if k==n else float(beta.isf(.00025,k+1,n-k))

def audit(n,counts,eta,span,bridge):
    if len(counts)!=5 or any(type(x)!=int or x<0 for x in counts) or sum(counts)!=n or not (0<eta<=1 and 0<=span<=2 and 0<=bridge<=1):
        raise ValueError
    k=counts[1]+counts[2]+counts[4]
    q=min(1,upper(n,k)/eta)
    z=min(.5,q)
    d=2*sqrt(z*(1-z))
    return dict(k=k,q=q,d=d,ordinary=min(1,d+span+bridge))

def example(m=0,span=.0002):
    return dict(n=20000000,counts=[14999999-m,1,0,5000000,m],eta=.8,span=span,bridge=.0003)

def run():
    plus=np.array([1.,0,0,1])/sqrt(2)
    minus=plus*np.array([1,1,1,-1])
    rng=np.random.default_rng(223500)
    errs=[]
    for _ in range(500):
        v=rng.normal(size=16)+1j*rng.normal(size=16)
        v/=np.linalg.norm(v)
        y=outcomes(v)
        errs.append(abs(y[1]+y[2]-np.linalg.norm(v.reshape(4,4)-v.reshape(4,4).T)**2/4))
    return {'v15.78':dict(max_error=float(max(errs))),
            'v15.79':dict(same=outcomes(np.kron(plus,plus)),opposite=outcomes(np.kron(plus,minus))),
            'v15.80':dict(range=frechet(.25,.25),shuffled=2*.25*.75),
            'v15.81':dict(true=[0,1,0,0],reported=[0,0,0,1],odd=0),
            'v15.82':[dict(k=k,q=upper(20000000,k)/.8) for k in [0,1,2,10]],
            'v15.83':dict(D_local=0.,D_full=1.,event=[1.,0.]),
            'v15.84':dict(span=float(np.ptp([-.0001,.0001])),difference=.5001-.4999),
            'v15.85':[dict(action=g,span=min(2,2*g),attained=float(abs(np.sin(2*g)))) for g in [0,.0001,.01,.1]],
            'v15.86':[audit(**example(k)) for k in [0,1,10]],
            'v15.87':[dict(span=s,margin=.002650824417100859-audit(**example(span=s))['ordinary']) for s in [0,.0002,.001,1]]}
if __name__=='__main__':
    print(json.dumps(run() if len(sys.argv)==1 else audit(**json.loads(Path(sys.argv[1]).read_text())),indent=2,allow_nan=False))
