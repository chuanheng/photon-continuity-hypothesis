"""M34. Conditional two-copy constraints, not laboratory certification."""
from math import sqrt,asin,degrees,log,log1p,ceil,expm1
import numpy as np
import sys,json
from pathlib import Path

def cap(q,product=False):
    if not 0<=q<=1 or type(product)!=bool:
        raise ValueError
    q=min(.5,q)
    return sqrt(2*q) if product else 2*sqrt(q*(1-q))

def needed(d,eta,product=False):
    if not (0<d<1 and 0<eta<=1):
        raise ValueError
    q=d*d/2 if product else d*d/(2*(1+sqrt(1-d*d)))
    return int(log(.00025)/log1p(-eta*q))+1

def audit(n,eta,bridge,product=False):
    if type(n)!=int or n<=0 or not 0<eta<=1 or not 0<=bridge<=1:
        raise ValueError
    q=min(1,-expm1(log(.00025)/n)/eta)
    return dict(q=q,ordinary=min(1,cap(q,product)+bridge))

def state(q):
    x,y=sqrt(1-q),sqrt(q)
    return np.array([[0,x+y],[x-y,0]])/sqrt(2)

def dist(A,B):
    return np.linalg.norm(A-B,ord='nuc')/2

def witness(q):
    a=state(q)
    x,y=a@a.T,a.T@a
    return dict(q=float(np.linalg.norm(a-a.T)**2/4),D=float(dist(x,y)),product_formula=cap(q,True))

def run():
    rng=np.random.default_rng(223400)
    gap=[]
    for _ in range(1000):
        a=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3))
        a/=np.linalg.norm(a)
        q=float(np.linalg.norm(a-a.T)**2/4)
        gap.append(float(dist(a@a.conj().T,a.T@a.conj())-cap(q)))
    lo=.002650824417100859
    return {'v15.68':dict(source='Hendrych et al., Fig. 4, perpendicular fit B',B=.112,
                        phase_deg=degrees(2*asin(sqrt(.112))),reported_deg=39.4),
            'v15.69':dict(optical_q=0,ordinary_D=float(dist(np.diag([1.,0]),np.diag([0.,1])))),
            'v15.70':[dict(q=q,bound=cap(q,True)) for q in [0,1e-6,.25,.5]],
            'v15.71':dict(max_gap=max(gap),checks=len(gap)),
            'v15.72':witness(.000001),
            'v15.73':dict(q=.25,same_D=0.,product_limit=cap(.25,True),joint_limit=cap(.25)),
            'v15.74':[dict(product=p,per_group=needed(lo,.8,p),total=4*needed(lo,.8,p)) for p in [True,False]],
            'v15.75':[dict(n=n,**audit(n,.8,0)) for n in [1000000,6000000,10000000]],
            'v15.76':[dict(bridge=b,gap=lo-audit(10000000,.8,b)['ordinary']) for b in [0,.0005,.001,1]],
            'v15.77':dict(main_lower=lo,required=needed(lo-.0005,.8),ordinary_example_q=.005**2/2,
                          unrestricted=1,actual_pairs=0)}

if __name__=='__main__':
    print(json.dumps(run() if len(sys.argv)==1 else audit(**json.loads(Path(sys.argv[1]).read_text())),indent=2,allow_nan=False))
