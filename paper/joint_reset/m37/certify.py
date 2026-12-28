"""M37. Uniform random eigenprobes and fixed sample sizes."""
import json,sys
from pathlib import Path
from math import log,ceil,sqrt,exp,log1p
import numpy as np
from scipy.stats import beta

P=np.diag([1.,0,0,1])
L=.002650824417100859
D=L-.0005

def metrics(E):
    R=E-P
    return [float(np.trace(P@(np.eye(4)-E)+(np.eye(4)-P)@E).real/4),
            float(np.ptp(np.linalg.eigvalsh(R)))]

def rotation(x):
    u=np.array([np.cos(x),np.sin(x),0,0])
    v=P.copy()
    v[0,0]=0
    return v+np.outer(u,u)

def upper(N,k):
    if type(N)!=int or N<1 or type(k)!=int or not 0<=k<=N:
        raise ValueError
    return 1. if k==N else float(beta.isf(1/8000,k+1,N-k))

def audit(N,wrong,unknown,n,zz,prep,drift,external):
    if type(n)!=int or n<=0 or any(type(x)!=int or x<0 for x in [wrong,unknown]) or len(zz)!=2 or any(len(row)!=3 or any(type(x)!=int or x<0 for x in row) or sum(row)!=n for row in zz) or not all(0<=x<=1 for x in (prep,drift,external)):
        raise ValueError
    e=min(1,upper(N,wrong+unknown)+prep)
    span=min(2,sqrt(8*e)+2*drift)
    (a,_,u),(b,_,v)=zz
    z=max(abs(a-b-v),abs(a+u-b))/n+sqrt(log(16000)/n)
    return dict(error=e,span=span,zz=z,ordinary=min(1,z+span+external))

def plan(d=D):
    if not 0<d<1:
        raise ValueError
    A,B=8*log(8000),2*log(16000)
    share=A**(1/3)/(A**(1/3)+B**(1/3))
    N=ceil(A/(share*d)**2)
    n=2*ceil(B/((1-share)*d)**2/4)
    return dict(share=share,N=N,n=n,total=N+2*n,old=2*ceil(log(8000)/d**2),
                separate=30*ceil(15*log(120000)/d**2),
                pooled=18*ceil(11*log(120000)/d**2))

def demo(**overrides):
    p=plan()
    n=p['n']
    data=dict(N=p['N'],n=n,wrong=0,unknown=0,zz=[[n//2,n//2,0]]*2,
              prep=0,drift=0,external=.0005)
    data.update(overrides)
    return data

def run():
    rng=np.random.default_rng(223700)
    gaps=[]
    for _ in range(1000):
        U,_=np.linalg.qr(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)))
        e,s=metrics((U*rng.random(4))@U.conj().T)
        gaps.append(s*s-8*e)
    p=plan()
    N=p['N']
    x=.001
    E=rotation(x)
    plus=np.array([1,1,0,0])/sqrt(2)
    return {'v15.98':dict(max_violation=max(gaps),ideal=metrics(P)),
            'v15.99':[dict(angle=t,error=metrics(rotation(t))[0],span=metrics(rotation(t))[1]) for t in [0,.0001,.001,.01,.1]],
            'v16.00':dict(diag_shift=float(E[0,0]-1),real_shift=float(plus@E@plus-.5),
                          phase_blind=float((E[0,0]+E[1,1])/2-.5)),
            'v16.01':[dict(k=k,**audit(**demo(wrong=k))) for k in [0,1,5]],
            'v16.02':[dict(prep=a,drift=b,**audit(**demo(prep=a,drift=b))) for a,b in [(0,0),(1e-7,0),(0,.0001)]],
            'v16.03':p,
            'v16.04':dict(pooled=p['pooled'],ratio=p['pooled']/p['total'],old_ratio=p['separate']/p['old']),
            'v16.05':[dict(e=e,one_group=exp(N*log1p(-e)),four_independent=exp(4*N*log1p(-e))) for e in [1e-9,1e-8,1e-7,1e-6]],
            'v16.06':dict(mixture=metrics(np.eye(4)/2),orthogonal_tag=[0,1],uncertified=audit(**demo(external=1))),
            'v16.07':[dict(d=d,slots=plan(d)['total']) for d in [D,D-.0002,D-.001]]}

if __name__=='__main__':
    print(json.dumps(run() if len(sys.argv)==1 else audit(**json.loads(Path(sys.argv[1]).read_text())),indent=2,allow_nan=False))
