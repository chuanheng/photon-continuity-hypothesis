"""M32. Randomized four-cell experiment, one order at a time."""
from math import log,expm1,sqrt,exp
from itertools import product
import json,sys
import numpy as np

def bound(n,k,r,eta,gamma=2,alpha=.00025):
    if type(n)!=int or n<=0 or type(k)!=int or not 0<=k<=n or not (0<r<1 and 0<eta<=1 and 0<gamma<1e4 and 0<alpha<1):
        raise ValueError("monitor inputs")
    return min(1,-expm1(-(log(1/alpha)+gamma*k)/n)/(r*eta*(-expm1(-gamma))/4))

def F(p,t):
    L=(1-t)*p
    return (L+sqrt(L*L+4*t*p))/2

def radius(n,r):
    return sqrt(8*log(4000)/n)/(1-r)

def audit(n,rows,r,eta,t,extra,blind,gamma=2):
    # per cell: monitor alarms, quiet, unknown, science hit, other, unknown
    a=np.array(rows)
    if a.shape!=(4,6) or a.dtype.kind not in 'iu' or a.min()<0 or a.astype(object).sum()!=n or not all(0<=v<=1 for v in [t,extra,blind]):
        raise ValueError("invalid roster")
    p=[min(1,blind+bound(n,int(a[i,0])+int(a[i,2]),r,eta,gamma)) for i in [1,2]]
    error=min(1,extra+sum(F(x,t) for x in p)/2)
    c=np.array([1.,-1.,1.,-1.])*2/(1-r)/n
    obs=float(a[:,3]@c)
    rad=radius(n,r)
    lo=obs+float(a[:,5]@np.minimum(0,c))-rad-error
    hi=obs+float(a[:,5]@np.maximum(0,c))+rad+error
    return dict(estimate=obs,occupancy=p,transfer=error,stat=rad,interval=[lo,hi])

def fixture():
    return dict(n=400000000,rows=[[k,25000000-k,0,y,75000000-y,0] for k,y in zip(
        [0,1,2,0],[8625000,7875000,6750000,6750000])],r=.25,eta=.38,t=.01,extra=0,blind=0)

def check_tree(depth=9):
    # adversarial occupancy follows previous alarm
    total=0.
    for seq in product([0,1],repeat=depth):
        prev=0
        v=1.
        for bit in seq:
            p=.95 if prev else .05
            q=.25*.38*p/4
            v*=(q*exp(-2) if bit else 1-q)/(1-q*(1-exp(-2)))
            prev=bit
        total+=v
    return total

def width(n,r):
    return radius(n,r)+F(bound(n,2,r,.38),.01)

def run():
    ex=fixture()
    n=ex['n']
    rng=np.random.default_rng(223200)
    p=rng.random((1000,10))
    a=audit(**ex)
    ex['rows'][1][1]-=1
    ex['rows'][1][2]+=1
    ex['rows'][1][4]-=75000
    ex['rows'][1][5]+=75000
    grid=[(width(n,i/100),i/100) for i in range(1,100)]
    return {'v15.48':dict(early_alarm=0,early_science=1,late_alarm=.25*.38/4),
            'v15.49':dict(tree_mass=check_tree(),leaves=2**9),
            'v15.50':[dict(k=k,p=bound(n,k,.25,.38)) for k in (0,1,2,10)],
            'v15.51':dict(min_gap=float(min(F(x.mean(),.01)-np.mean([F(z,.01) for z in x]) for x in p)),
                            burst=F(1,.01)*.0001,flat=F(.0001,.01)),
            'v15.52':a,
            'v15.53':audit(**ex),
            'v15.54':[dict(r=r,width=width(n,r)) for r in [.05,.25,.5,.9,min(grid)[1]]],
            'v15.55':[dict(gamma=g,p=bound(n,2,.25,.38,g,.00025/4),fixed=bound(n,2,.25,.38,g)) for g in [.5,1,2,4]],
            'v15.56':[dict(e=e,interval=audit(**dict(fixture(),extra=e))['interval']) for e in [0,.004,.005,1]],
            'v15.57':dict(ordinary=([.115,.105,.09,.09]),matched=(.115-.105+.09-.09)/2,
                           lower=a['interval'][0],upper=a['interval'][1])}

if __name__=='__main__':
    print(json.dumps(run() if len(sys.argv)==1 else audit(**json.loads(open(sys.argv[1]).read())),indent=2,allow_nan=False))
