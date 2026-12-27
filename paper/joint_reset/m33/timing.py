"""M33. Synthetic audit of assignment and response errors."""
import sys,json
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'m32'))
import routing as R
import numpy as np
from math import isfinite

def margin(random_ns,seal_ns,delay_min,clock_error,advance):
    if not all(map(isfinite,[random_ns,seal_ns,delay_min,clock_error,advance])) or min(delay_min,clock_error,advance)<0:
        raise ValueError
    return random_ns-seal_ns+delay_min-clock_error-advance

def probability(eta,arm,tau,relative):
    # TV loss is applied after the likelihood floor
    return min(1,(eta+tau/arm)/(1-relative))

def robust(n,rows,r,eta,t,extra,blind,tau,relative,gamma=2):
    if not 0<=tau<=1 or not 0<=relative<1:
        raise ValueError
    x=R.audit(n,rows,r,eta,t,extra,blind,gamma)
    p=[min(1,blind+probability(R.bound(n,rows[i][0]+rows[i][2],r,eta,gamma),r/4,tau,relative)) for i in [1,2]]
    drift=4*tau/(1-r)+2*relative
    err=min(1,extra+sum(R.F(v,t) for v in p)/2)
    change=drift+err-x['transfer']
    lo,hi=x['interval']
    return dict(p=p,transfer=err,score_bias=drift,interval=[lo-change,hi+change])

def audit(tau=0,relative=0,extra=0):
    return robust(**dict(R.fixture(),tau=tau,relative=relative,extra=extra))

def threshold():
    low,high=0.,1.
    for _ in range(60):
        mid=(low+high)/2
        if audit(mid)['interval'][0]>0:
            low=mid
        else:
            high=mid
    return [low,high]

def run():
    rng=np.random.default_rng(223300)
    r=.25
    q=np.array([r/4]*4+[(1-r)/4]*4)
    s=np.array([0.]*4+[1,-1,1,-1])*2/(1-r)
    w=q.copy()
    w[4]+=.001
    w[5]-=.001
    u=rng.dirichlet(np.ones(8),size=2000)
    return {'v15.58':[margin(105,100,2,3,z) for z in [1,4,6]],
            'v15.59':dict(marginal=r,conditional=[0.,1.],tv=2*r*(1-r)),
            'v15.60':dict(shift=float((w-q)@s),tv=float(abs(w-q).sum()/2),
                           max_gap=float(np.max(abs((u-q)@s)-np.abs(u-q).sum(1)*2/(1-r)))),
            'v15.61':[dict(tau=z,added=z*4/r) for z in [0,1e-7,1e-5,.0625]],
            'v15.62':[audit(tau=z) for z in [0,1e-6,1e-5,.0001]],
            'v15.63':[audit(relative=z) for z in [0,.0001,.001,.003]],
            'v15.64':dict(bracket=threshold()),
            'v15.65':[audit(tau=1e-5,extra=z) for z in [0,.003,.004]],
            'v15.66':dict(clock_only=audit(tau=1),trusted=audit(tau=1e-5,relative=.0001,extra=.0002)),
            'v15.67':dict(ordinary=[.115,.105,.09,.09],theta=(.115-.105+.09-.09)/2,interval=audit(1e-5)['interval'])}

if __name__=='__main__':
    print(json.dumps(run() if len(sys.argv)==1 else robust(**json.loads(Path(sys.argv[1]).read_text())),indent=2,allow_nan=False))
