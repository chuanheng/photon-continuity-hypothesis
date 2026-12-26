"""Matched action/control, two orders. Synthetic data and fixed-n inference."""
import json,sys
from math import log,sqrt,ceil
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'m26'))
from challenge import limits,mix
seed=222700
W=np.array([[1,-1,1,-1],[1,-1,-1,1]],float)/2
def obs(d,artifact,odd,miss=0.):
    return np.array([d+artifact+odd+miss,artifact+odd,d+artifact-odd+miss,artifact-odd])
def table(v,n=2000000):
    a=np.zeros((4,2,5),int)
    a[:,:,0]=np.rint(n*(.1+np.outer(v,[.5,-.5]))).astype(int)
    a[:,:,1]=n//10
    a[:,:,3]=n//1000
    a[:,:,4]=n//10000
    a[:,:,2]=n-a.sum(2)
    return a
def audit(counts,n,rho,alpha=.008):
    t=np.asarray(counts)
    if (t.shape!=(4,2,5) or t.dtype.kind not in 'iu' or type(n)!=int or not 1<=n<=10**12 or
        t.min()<0 or t.max()>n or (t.sum(2)!=n).any() or not 0<=rho<=2 or not 0<alpha<1):
        raise ValueError('input')
    d=(t[:,0,0].astype(float)-t[:,1,0])/n
    l,h=d-t[:,1,4]/n,d+t[:,0,4]/n
    rad=sqrt(log(4/alpha)/n)
    low=np.maximum(W,0)@l+np.minimum(W,0)@h-rad-rho
    high=np.maximum(W,0)@h+np.minimum(W,0)@l+rad+rho
    return dict(point=(W@d).tolist(),radius=rad,even=[low[0],high[0]],odd=[low[1],high[1]])
def run():
    y=np.array([.06,.033,.028,.0082])
    v=obs(y[-1],.004,.002)
    naive=y.copy()
    naive[-1]=v[::2].mean()
    x=obs(.0082,0.,0.,.004)
    z=obs(.0122,0.,0.)
    r=.0006
    a=table(v)
    # Simple noncommuting population reset maps f(t)=.1t+.02 g(t)=.2t+.01
    f=lambda t:.1*t+.02
    g=lambda t:.2*t+.01
    # single-history population response on H0; H1 stays at 0
    orders=np.array([g(f(.4)),f(g(.4))])
    # afterpulse model with a preceding trigger disparity
    times=np.array([0.,1.,2.,5.])
    tail=.2*.03*np.exp(-times)
    rng=np.random.default_rng(seed)
    shifts=rng.uniform(-r,r,(5000,2))
    shift=(shifts@np.array([[1.,1.],[1.,-1.]]))/2
    u=a.copy()
    u[0,0,4]+=2000
    u[0,0,2]-=2000
    q=.02
    latent=np.array([.06,.03,.02,0])
    plus,minus=[float(mix(.1,.2,t)[-1]@latent) for t in (.1,0)]
    n=2000000
    h0=sqrt(log(1000)/n)+.0002+r
    h1=sqrt(log(1500)/n)+.0001
    corrected=limits(y,.1,.2,[0,.1],max(h0,h1))
    return {'v14.98':dict(observed=v.tolist(),naive=limits(naive,.1,.2,[0,.1]),corrected=limits(y,.1,.2,[0,.1])),
            'v14.99':dict(order_average=float(v[::2].mean()),raw_odd=float((v[0]-v[2])/2),corrected=(W@v).tolist()),
            'v15.00':dict(orders=orders.tolist(),odd=float(np.diff(orders)[0]/-2),common=float(orders.mean())),
            'v15.01':dict(times=times.tolist(),differences=tail.tolist(),threshold_time=log(.006/.0006)),
            'v15.02':dict(alias1=x.tolist(),alias2=z.tolist(),max_gap=float(abs(x-z).max())),
            'v15.03':dict(max_joint=float(abs(shift).sum(1).max()),rho=r),
            'v15.04':dict(example=dict(counts=a.tolist(),n=n,rho=r),**audit(a,n,r)),
            'v15.05':dict(extra_unknown=audit(u,n,r),asymmetric=[plus,minus],odd=(plus-minus)/2),
            'v15.06':dict(full=corrected,shared_radius=max(h0,h1),D_radius=h0,ABC_radius=h1),
            'v15.07':dict(target=.004,physical_floor=r,unknown_each=.0001,
                 threshold_n=ceil(log(500)/(.004-r-.0002)**2),
                 power_n=ceil(((sqrt(log(500))+sqrt(log(10)))/(.004-2*r-.0004))**2))}
if __name__=='__main__':
    print(json.dumps(run() if len(sys.argv)==1 else audit(**json.loads(Path(sys.argv[1]).read_text())),indent=2,allow_nan=False))
