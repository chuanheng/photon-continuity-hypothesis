"""Four signed history contrasts. Rows A both, B spin, C loop, D neither."""
import json,itertools,sys
from math import sqrt,log
import numpy as np
seed=222500
beta=np.array([0.,.02,.03,.01])
def design(r,s):
    if not 0<=r<1 or not 0<=s<1: raise ValueError('retention')
    return np.array([[1,x,y,x*y] for x,y in [(1,1),(r,1),(1,s),(r,s)]])

def intercept(r,s):
    design(r,s)
    return np.array([r*s,-s,-r,1])/((1-r)*(1-s))

def envelope(low,high,rx,sy):
    low,high=np.asarray(low),np.asarray(high)
    if low.shape!=(4,) or high.shape!=(4,) or not np.all((-1<=low)&(low<=high)&(high<=1)):
        raise ValueError('interval')
    if any(len(z)!=2 or not 0<=z[0]<=z[1]<1 for z in (rx,sy)):raise ValueError('box')
    ends=[]
    for r,s in itertools.product(rx,sy):
        w=intercept(r,s)
        ends.extend([w@np.where(w>=0,l,h) for l,h in [(low,high),(high,low)]])
    return [float(min(ends)),float(max(ends))]

def audit(counts,n,rx,sy):
    # group x history x [target, other, no click, explicit failure, unknown]
    t=np.asarray(counts)
    if type(n)!=int or not 1<=n<=10**12 or t.shape!=(4,2,5) or t.dtype.kind not in 'iu' or t.min()<0 or t.max()>n or not np.all(t.sum(2)==n):
        raise ValueError('roster')
    d=(t[:,0,0].astype(float)-t[:,1,0])/n
    radius=sqrt(log(1000)/n)
    lo=np.maximum(-1,d-t[:,1,4]/n-radius)
    hi=np.minimum(1,d+t[:,0,4]/n+radius)
    return dict(radius=radius,D=[float(lo[-1]),float(hi[-1])],baseline=envelope(lo,hi,rx,sy))

def fixture(d,n=2000000):
    a=np.zeros((4,2,5),int)
    a[:,:,0]=np.rint(n*(.1+np.outer(d,[.5,-.5]))).astype(int)
    a[:,:,1]=n//10
    a[:,:,3]=n//1000
    a[:,:,4]=n//2000
    a[:,:,2]=n-a.sum(2)
    return a

def run():
    r,s=.1,.2
    X=design(r,s)
    d=X@beta
    w=intercept(r,s)
    e=design(0,0)
    signed=np.array([0.,.03,-.02,0.])
    mixed=d.copy()
    mixed[-1]+=.03*(d[0]-d[-1])
    rng=np.random.default_rng(seed)
    box=([.08,.12],[.18,.22])
    p=rng.uniform([.08,.18],[.12,.22],(2000,2))
    val=np.array([intercept(*a)@d for a in p])
    a=fixture(d)
    enriched=fixture(d+.008)
    # standard, uncontrolled material bit, preparation H0/H1, retained with probability .008
    aliases=np.stack([.1+d/2,.1-d/2],axis=1)+.004*np.array([1,-1])
    standard=np.array([[.096+y/2+.008,.096-y/2] for y in d])
    return {'78':dict(contrasts=d.tolist(),ideal_fit=np.linalg.solve(e,d).tolist()),
            '79':dict(signed=(e@signed).tolist(),abs_fit=np.linalg.solve(e,abs(e@signed)).tolist()),
            '80':dict(weights=w.tolist(),fit=np.linalg.solve(X,d).tolist(),amplification=float(abs(w).sum())),
            '81':dict(range=envelope(d,d,*box),sample=[float(min(val)),float(max(val))]),
            '82':dict(actual_D=float(mixed[3]),spurious=float(w@mixed),max_joint=min(r,s),independent=r*s,
                      correlated_bias=float(w[3]*(min(r,s)-r*s)*beta[-1])),
            '83':dict(consistency=float(d[0]-d[1]-d[2]+d[3]),without_interaction=float((X@np.r_[beta[:3],0])[-1])),
            '84':dict(table=a.tolist(),**audit(a,2000000,*box)),
            '85':dict(table=enriched.tolist(),**audit(enriched,2000000,*box)),
            '86':{str(t):float(abs(intercept(t,t)).sum()) for t in (0,.1,.5,.9,.99)},
            '87':dict(register=standard.tolist(),constant=aliases.tolist(),max_diff=float(abs(aliases-standard).max()))}
if __name__=='__main__':
    print(json.dumps(run() if len(sys.argv)==1 else audit(**json.load(open(sys.argv[1]))),indent=2,allow_nan=False))
