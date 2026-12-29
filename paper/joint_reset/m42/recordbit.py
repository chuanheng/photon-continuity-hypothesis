"""M42: a conditional tradeoff for one reference setting, not identity detection."""
from math import sqrt,log,ceil,isfinite
import json,sys
from pathlib import Path
import numpy as np

def limit(p):
    if not .5<=p<=1:
        raise ValueError
    return 2*sqrt(2-(2*p-1)**2)

def guess(s):
    if not 0<=s<=2*sqrt(2)+1e-12:
        raise ValueError
    return (1+sqrt(max(0,min(1,2-s*s/4))))/2

def dilation(p):
    # A reference, B readout, C record. Bell input, controlled real rotation.
    g=2*p-1
    t=sqrt(max(0,1-g*g))
    v=np.zeros(8)
    v[0],v[6],v[7]=np.array([1,t,g])/sqrt(2)
    Z=np.diag([1.,-1])
    X=np.array([[0.,1.],[1.,0.]])
    I=np.eye(2)
    mean=lambda a,b,c:float(v@np.kron(a,np.kron(b,c))@v)
    b0,b1=[(Z+s*t*X)/sqrt(1+t*t) for s in [1,-1]]
    S=mean(Z,b0+b1,I)+mean(X,b0-b1,I)
    corr=mean(Z,I,g*Z-t*X)
    rho=v.reshape(4,2)@v.reshape(4,2).T
    # Classical phase flip with the same AB marginal.
    plus=np.array([1,0,0,1])/sqrt(2)
    minus=np.array([1,0,0,-1])/sqrt(2)
    plain=((1+t)*np.outer(plus,plus)+(1-t)*np.outer(minus,minus))/2
    return dict(S=S,p=(1+corr)/2,visibility=t,ordinary_gap=float(abs(rho-plain).max()))

def test(n,rows,p0,alpha=.01):
    if type(n)!=int or n<=0 or len(rows)!=4 or not 0<alpha<1 or any(len(row)!=3 or any(type(v)!=int or v<0 for v in row) or sum(row)!=n for row in rows):
        raise ValueError
    # signed products (+++- convention), rows count favorable, unfavorable, unknown
    score=sum(2*x[0]/n-1 for x in rows)
    lower=score-sqrt(8*log(1/alpha)/n)
    return dict(worst_score=score,lower=lower,ceiling=limit(p0),margin=lower-limit(p0))

def demo():
    return dict(n=10000,rows=[[7975,2025,0]]*4,p0=.95)

def run():
    rng=np.random.default_rng(224200)
    results=[dilation(p) for p in rng.uniform(.5,1,500)]
    return {'v16.48':dict(pure_label_p=.5,perfect_record_p=1.,setting=0),
            'v16.49':[dilation(p) for p in [.5,.75,.9,.95,1.]],
            'v16.50':dict(max_abs_residual=max(abs(r['S']**2+4*(2*r['p']-1)**2-8) for r in results)),
            'v16.51':[dict(p=p,S_limit=limit(p)) for p in [.8,.9,.95,.99,1.]],
            'v16.52':dict(source='arXiv:1508.07754v4, CHSH, 100 ns, coincidence rates',S=2.38,quoted=.12,
                           center=guess(2.38),minus_one=guess(2.38-.12),minus_two=guess(2.38-.24)),
            'v16.53':[dict(eta=u,p=.5+.5*u,ceiling=limit(.5+.5*u)) for u in [0,.1,.5,.9,1]],
            'v16.54':dict(postselected=4.,accept=.25,random_completion=1.),
            'v16.55':dict(gap=max(r['ordinary_gap'] for r in results),record_without_visibility=dilation(1.)),
            'v16.56':dict(**test(**demo()),n_per_setting=int(8*log(100)/(2.38-limit(.95))**2)+1),
            'v16.57':dict(minimum_effect_from_H1=0.,at_p95=2*sqrt(2)-limit(.95),best_ordinary_gap=0.)}
if __name__=='__main__':
    print(json.dumps(run() if len(sys.argv)==1 else test(**json.loads(Path(sys.argv[1]).read_text())),indent=2,allow_nan=False))
