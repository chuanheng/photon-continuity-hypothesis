"""M40. Synthetic, fixed-size assessment. Permutations act only on photon ports."""
from itertools import permutations
from math import sqrt,log,ceil
import numpy as np
from pathlib import Path
import json,sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'m39'))
import lossbook as l

def average(K,cyclic=False):
    orders=[np.roll(np.arange(4),s) for s in range(4)] if cyclic else permutations(range(4))
    return np.mean([K[np.ix_([*p,4],[*p,4])] for p in orders],axis=0)

def matrix(a,w,d):
    if not(0<=a<=1 and 0<=w<=1-a+1e-14 and 0<=d<=1):
        raise ValueError
    B=np.full((5,5),w/3)
    np.fill_diagonal(B,a)
    B[4,:]=1-a-w
    B[:4,4]=d/4
    B[4,4]=1-d
    return B

def inverse_norm(B):
    V=np.linalg.inv(B)
    return float(max(l.tv(x,y) for x in V.T for y in V.T))

def validate(n,counts,k):
    if type(n)!=int or n<1 or len(counts)!=k or any(type(i)!=int or i<0 for i in counts) or sum(counts)!=n:
        raise ValueError('calibration roster')

def calibration(m,light,vacuum):
    validate(m,light,4)
    validate(m,vacuum,3)
    a,w,_,u=light
    dark,_,f=vacuum
    t=(a-(w+u)/3)/m-4/3*sqrt(log(8000)/(2*m))
    s=(a+w-dark-f)/m-sqrt(log(8000)/m)
    return dict(t=t,s=s,gamma=max(0,min(t,s)))

def evaluate(m,light,vacuum,**data):
    c=calibration(m,light,vacuum)
    return {**c,**l.bound(eta=c['gamma'],**data)}

def example():
    return dict(m=1000000,light=[630000,6000,364000,0],vacuum=[1000,999000,0],
                n=30000000,rows=[[4725000]*4+[11100000,0] for i in range(2)],residual=.00005,external=.0005)

def cyclic_example():
    K=np.eye(5)
    K[:4,:4]=(.5*np.eye(4)+.5*np.roll(np.eye(4),1,axis=0))
    v=np.array([.5,-.5,.5,-.5,0])
    return [float(np.linalg.norm(average(K,c)@v,1)/2) for c in [True,False]]

def run():
    rng=np.random.default_rng(224000)
    K=rng.dirichlet(np.ones(5),size=5).T
    a=np.trace(K[:4,:4])/4
    w=1-a-K[4,:4].mean()
    d=1-K[4,4]
    err=[]
    for _ in range(500):
        a1,w1,d1=rng.uniform(.4,.9),rng.uniform(0,.07),rng.uniform(0,.2)
        B=matrix(a1,w1,d1)
        err.append(abs(1/inverse_norm(B)-min(a1-w1/3,a1+w1-d1)))
    ex=example()
    c=evaluate(**ex)
    total=8*(ex['m']+ex['n'])
    return {'v16.28':dict(max_error=float(abs(average(K)-matrix(a,w,d)).max())),
            'v16.29':dict(cyclic_full=cyclic_example()),
            'v16.30':dict(t=.63-.006/3,s=.636-.001,
                          singular_port=float(np.linalg.matrix_rank(matrix(.15,.45,.001))),
                          singular_vacuum=float(np.linalg.matrix_rank(matrix(.63,.006,.636)))),
            'v16.31':dict(max_error=float(max(err)),cases=len(err)),
            'v16.32':calibration(ex['m'],ex['light'],ex['vacuum']),
            'v16.33':c,
            'v16.34':[dict(b=b,**evaluate(**dict(ex,residual=b))) for b in [0,.00005,.0004,.0005]],
            'v16.35':dict(all_local=total,main_plus_local=total+800000000,
                          hours=(total+800000000)/18000000,
                          plan_if_same=l.plan(c['gamma'],.00005),plan_worst=l.plan(c['gamma'],.00005,.0001)),
            'v16.36':dict(calibrated=float(1/inverse_norm(matrix(.63,.006,.001))),
                           collapsed=0.,tv_inputs=1.),
            'v16.37':dict(target=l.L,slack=l.L-c['ordinary'],raw_slack=c['gamma']*l.D-c['radius']-.0001,
                          signal=[.005*t for t in [0.,.628,.635]])}

if __name__=='__main__':
    print(json.dumps(run() if len(sys.argv)==1 else evaluate(**json.loads(Path(sys.argv[1]).read_text())),indent=2,allow_nan=False))
