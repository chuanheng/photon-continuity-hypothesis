"""M38. Two-qubit phase averaging, conditional design only."""
from pathlib import Path
import json,sys
import numpy as np
from math import sqrt,log,ceil
L=.002650824417100859
D=L-.0005
signs=np.array([[1,1,1,1],[1,-1,1,-1],[1,1,-1,-1],[1,-1,-1,1]])
subsets=np.array([[(i>>j)&1 for j in range(4)] for i in range(1,15)])

def mask(X,w):
    return sum(p*s[:,None]*X*s[None,:] for p,s in zip(w,signs))

def design(d=D,risk=.10):
    if not (0<d<1 and 0<risk<1):
        raise ValueError
    base=sqrt(log(56000))
    tail=sqrt(log(56/risk))
    return dict(center=ceil((base/d)**2),buffered=ceil(((base+tail)/d)**2))

def audit(n,rows,tv,gate,external):
    if type(n)!=int or n<=0 or len(rows)!=2 or any(len(row)!=5 or any(type(i)!=int or i<0 for i in row) or sum(row)!=n for row in rows) or not all(0<=z<=1 for z in (tv,gate,external)):
        raise ValueError
    a,b=rows
    delta=[i-j for i,j in zip(a[:4],b[:4])]
    score=max(0,max(sum(int(t)*v for t,v in zip(s,delta))+a[-1] for s in subsets))/n
    radius=sqrt(log(56000)/n)
    floor=(3*max(a[-1],b[-1])+min(a[-1],b[-1]))/(4*n)
    return dict(score=score,missing_floor=floor,radius=radius,ordinary=min(1,score+radius+2*tv+2*gate+external))

def example(m=0):
    n=4*ceil(design()['buffered']/4)
    h=n//4
    return dict(n=n,rows=[[h-m,h,h,h,m],[h,h,h,h,0]],tv=.00005,gate=.00005,external=.0003)

def power(n,delta=0):
    rng=np.random.default_rng(223800)
    a=rng.multinomial(n,[.25+delta,.25-delta,.25,.25],size=(20000,4))
    b=rng.multinomial(n,[.25]*4,size=(20000,4))
    scores=abs(a-b).sum(axis=2)/(2*n)
    return float(np.mean((scores.max(axis=1)+sqrt(log(56000)/n))<D))

def run():
    rng=np.random.default_rng(223800)
    err=[]
    for _ in range(500):
        x=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
        rho=x@x.conj().T/np.linalg.norm(x)**2
        err.append(float(abs(mask(rho,[.25]*4)-np.diag(rho.diagonal())).max()))
    u=np.array([1.,0,0,1])/sqrt(2)
    v=u*signs[1]
    diff=np.outer(u,u)-np.outer(v,v)
    distance=lambda x:float(np.linalg.norm(x,ord='nuc')/2)
    n=example()['n']
    total=8*n
    return {'v16.08':dict(max_error=max(err)),
            'v16.09':dict(independent=distance(mask(diff,[.25]*4)),shared=distance(mask(diff,[.5,0,0,.5]))),
            'v16.10':dict(parity=[1,1],distribution_tv=distance(np.diag([1.,0,0,-1]))),
            'v16.11':[audit(**example(m)) for m in [0,1000,20000]],
            'v16.12':[dict(tv=z,observed=distance(mask(diff,[.25+z,.25-z,.25,.25]))) for z in [0,.00005,.001,.2]],
            'v16.13':dict(blind=distance(mask(diff,[.25]*4)),
                          informed=float(np.mean([(u*s)@(s[:,None]*diff*s[None,:])@(u*s) for s in signs]))),
            'v16.14':dict(**design(),n=n,all_slots=total,center_success=power(design()['center']),
                         equal_success=power(n),shifted_success=power(n,.0015)),
            'v16.15':dict(window=total,with_main=total+800000000,
                         hours=[dict(hz=r,local=total/(r*.5*3600),combined=(total+800000000)/(r*.5*3600)) for r in [1000,10000,100000]]),
            'v16.16':dict(before=distance(diff),after=distance(mask(diff,[.25]*4)),diagonal_after=distance(mask(np.diag([1.,0,0,-1]),[.25]*4))),
            'v16.17':[dict(reserve=d,n=design(D-d)['buffered']) for d in [0,.0005,.001,.0015]]}
if __name__=='__main__':
    print(json.dumps(run() if len(sys.argv)==1 else audit(**json.loads(Path(sys.argv[1]).read_text())),indent=2,allow_nan=False))
