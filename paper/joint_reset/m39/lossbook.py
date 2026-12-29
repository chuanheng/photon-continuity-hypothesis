"""M39. Four outputs plus logged no-click and separate unknown."""
import json,sys
from math import sqrt,log,ceil
from pathlib import Path
import numpy as np
L=.002650824417100859
D=L-.0005
sets=np.array([[(i>>j)&1 for j in range(5)] for i in range(1,31)])

def score(n,rows):
    if type(n)!=int or n<1 or len(rows)!=2 or any(len(a)!=6 or any(type(x)!=int or x<0 for x in a) or sum(a)!=n for a in rows):
        raise ValueError('roster')
    a,b=rows
    d=[x-y for x,y in zip(a[:5],b[:5])]
    return max(sum(int(j)*k for j,k in zip(s,d))+a[5] for s in sets)/n

def bound(n,rows,eta,residual,external):
    if not all(0<=x<=1 for x in (eta,residual,external)):
        raise ValueError
    z=score(n,rows)
    r=sqrt(log(120000)/n)
    return dict(tv=z,radius=r,ordinary=min(1,(z+r+2*residual)/eta+external) if eta else 1.)

def plan(eta,residual=0,h=0):
    if not all(0<=x<=1 for x in (eta,residual,h)):
        raise ValueError
    b=eta*D-2*residual-h
    if b<=0:
        return None
    return ceil(((sqrt(log(120000))+sqrt(log(1200)))/b)**2)

def example(m=0):
    n=40000000
    return dict(n=n,rows=[[6300000-m,6300000,6300000,6300000,14800000,m],
                          [6300000]*4+[14800000,0]],eta=.63,residual=0,external=.0005)

def tv(a,b):
    return float(abs(np.array(a)-np.array(b)).sum()/2)

def thin(p,e):
    y=np.array(p)[:4]*np.array(e)
    return np.r_[y,1-y.sum()]

def run():
    rng=np.random.default_rng(223900)
    gaps=[]
    for _ in range(1000):
        p,q=rng.dirichlet(np.ones(5),2)
        e=rng.random(4)
        gaps.append(min(e)*tv(p,q)-tv(thin(p,e),thin(q,e)))
    p=[.8,0,0,0,.2]
    q=[.6,0,0,0,.4]
    x,y=thin(p,[.6]*4),thin(q,[.8]*4)
    masks=np.array([[c,c*b,c*a,c*a*b,1] for a in [1,-1] for b in [1,-1] for c in [1,-1]])
    return {'v16.18':dict(public_no_click=.37,efficiency=1-.37,independent=.65,public_dark=5.9e-6),
            'v16.19':dict(two_bits=float(masks[::2,0]@masks[::2,4]/4),
                          three_bits=float(masks[:,0]@masks[:,4]/8)),
            'v16.20':dict(input=tv(p,q),observed=tv(thin(p,[.63]*4),thin(q,[.63]*4)),selected=0.),
            'v16.21':dict(max_gap=float(max(gaps)),tight=tv(thin([1,0,0,0,0],[.3,.5,.8,1]),[0,0,0,0,1])),
            'v16.22':dict(left=x.tolist(),right=y.tolist(),observed=tv(x,y),input=tv(p,q)),
            'v16.23':[bound(**example(m)) for m in [0,10000,40000]],
            'v16.24':[dict(eta=e,n=plan(e)) for e in [1,.9,.8,.63,.59,.5,.2,.1]],
            'v16.25':[dict(residual=b,n=plan(.63,b)) for b in [0,.0001,.0005,.0007]],
            'v16.26':dict(slack=.63*D-sqrt(log(120000)/40000000),old_unknown=.37),
            'v16.27':dict(phase_only=[1.,0.],population=[1.,1.],ordinary=bound(**example())['ordinary'])}
if __name__=='__main__':
    print(json.dumps(run() if len(sys.argv)==1 else bound(**json.loads(Path(sys.argv[1]).read_text())),indent=2,allow_nan=False))
