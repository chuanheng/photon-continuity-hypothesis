"""M31. All-slot filter and monitor audit. No experimental data."""
from math import sqrt
from scipy.stats import beta
import numpy as np
import json,sys

def unit(*xs):
    if not all(0<=x<=1 for x in xs):
        raise ValueError("outside [0,1]")

def distance(p,t):
    unit(p,t)
    loss=(1-t)*p
    return (loss+sqrt(loss**2+4*t*p))/2

def allowed(e,t):
    unit(e,t)
    return e**2/(t+(1-t)*e) if e else 0.

def matrix(p,t):
    z=sqrt(p*(1-p)*t)
    return np.array([[-p,z,0],[z,t*p,0],[0,0,(1-t)*p]])

def upper(n,k,missing=0,alpha=.00025):
    if any(type(v)!=int or v<0 for v in (n,k,missing)) or not n or k+missing>n or not 0<alpha<1:
        raise ValueError("invalid monitor manifest")
    return 1. if k+missing==n else float(beta.isf(alpha,k+missing+1,n-k-missing))

def audit(n,k,missing,eta,t,dark=0,blind=0,extra=0):
    unit(eta,t,dark,blind,extra)
    u=upper(n,k,missing)
    if dark>u:
        raise ValueError("dark lower bound conflicts with data")
    v=(u-dark)/(1-dark) if dark<1 else 1.
    p=min(1,blind+v/eta) if eta else 1.
    return dict(alarm=u,p=p,error=min(1,distance(p,t)+extra))

def floor(M,radius=0):
    M=np.asarray(M)
    unit(radius)
    if M.ndim!=2 or M.shape[0]!=M.shape[1] or not np.array_equal(M,M.conj().T):
        raise ValueError
    ev=np.linalg.eigvalsh(M)
    if ev.min() < -1e-12 or ev.max()>1+1e-12:
        raise ValueError
    return max(0.,float(ev.min())-radius)

def run():
    M=np.array([[.4,.4],[.4,.4]])
    B=np.diag([1,-1])@M@np.diag([1,-1])
    rng=np.random.default_rng(223100)
    n=10000000
    p=.0001
    return {'v15.38':dict(diagonal=M.diagonal().tolist(),floor=floor(M)),
            'v15.39':[dict(weight=w,eta=floor(w*M+(1-w)*B,.02)) for w in [0,.25,.5,.75,1]],
            'v15.40':dict(good=.01,bad=.81,cross=.09,alarm=float(np.array([9.,-1])@np.array([[.01,.09],[.09,.81]])@np.array([9.,-1])/82),p=1/82),
            'v15.41':[upper(n,0),upper(n,2),upper(n,2,3)],
            'v15.42':[audit(n,10,0,.38,.01,d) for d in [0,5e-7]],
            'v15.43':dict(max_error=float(max(abs(np.linalg.norm(matrix(x,y),ord="nuc")/2-distance(x,y)) for x,y in rng.random((1000,2))))),
            'v15.44':[dict(t=t,all=distance(p,t),selected=sqrt(t*p/(1-p+t*p))) for t in [0,.0001,.01,1]],
            'v15.45':[dict(t=t,pmax=allowed(.0002,t)) for t in [0,.0001,.01,1]],
            'v15.46':[audit(n,0,0,.38,.01,blind=b) for b in [0,1e-5,1]],
            'v15.47':[audit(n,2,0,.38,.01,extra=e) for e in [0,.0001,1]]}

if __name__=='__main__':
    print(json.dumps(run() if len(sys.argv)==1 else audit(**json.loads(open(sys.argv[1]).read())),indent=2,allow_nan=False))
