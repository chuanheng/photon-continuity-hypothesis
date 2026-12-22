"""M20 interim. Population diagnostics only. Never infer a p-value from frequencies."""
import csv,json,sys
from math import sqrt
from pathlib import Path
import numpy as np
seed=222000
G=np.array([[1,-.5,0],[0,1.5,0],[0,0,1.]])
tau=np.sqrt([1.2,.8,1])
w=np.stack([tau@G,(1/tau)@G])

def missed_x(U,h):
    if not (0<=h<=1 and 0<=U<=1):
        raise ValueError("probabilities")
    return min(h,U+1-h)

def envelope(z):
    z=np.asarray(z,float)
    if z.shape!=(3,3) or not np.isfinite(z).all() or z.min()<0 or abs(z.sum()-1)>1e-10:
        raise ValueError('Z mass')
    filled=z[:2]+z[2]/2
    debit=float(abs(w[0]-w[1])@z[2]/2)
    return dict(filled=filled.tolist(),naive=float((w*filled).sum()),
                debit=debit,corrected=min(1.,float((w*filled).sum())+debit),
                balanced=bool((abs(z[0]-z[1])<=z[2]+1e-14).all()))

def read(file,n):
    # n from a separate, locked enrollment list. One row per admitted slot.
    count=np.zeros((2,3,3),int)
    if type(n)!=int or n<1:
        raise ValueError('roster')
    with open(file,encoding='utf-8',newline='') as f:
        it=csv.reader(f,strict=True)
        if next(it,None)!=['slot','basis','control','pol']:
            raise ValueError('header')
        for i,line in enumerate(it,1):
            slot,b,c,p=line
            if slot!=str(i):
                raise ValueError('gap or duplicate')
            count[['X','Z'].index(b),['+','-','?'].index(c),['C','E','N'].index(p)]+=1
    if count.sum()!=n or min(count.sum((1,2)))==0:
        raise ValueError('incomplete')
    return count

def diagnose(count):
    x,z=count/count.sum((1,2))[:,None,None]
    r=envelope(z)
    h=float(x[:2].sum())
    return dict(mode='population plug-in only; no empirical verdict',counts=count.tolist(),
                z=r,h=h,x_zero=float(x[0].sum()-x[1].sum()),x_upper=missed_x(r['corrected'],h))

def run():
    p=np.array([[.2,.2,.6],[.24,.16,.6]])
    U=np.sqrt(p.prod(axis=0)).sum()
    # Equal true Z rows. Suppress +C and -E, leave the photon outcome intact.
    z=np.array([[19,9,45],[21,7,45],[2,2,0]])/150
    r=envelope(z)
    pplus=(1+U)/2
    rng=np.random.default_rng(seed)
    # Arbitrary outcome-conditioned retention, including mixtures across polarization.
    valid=rng.random((20000,2))*[pplus,1-pplus]
    h=valid.sum(1)
    return {'28':dict(U=U,peak=pplus,at_9999=missed_x(U,.9999),
                      min_slack=float(min(np.minimum(h,U+1-h)-(valid[:,0]-valid[:,1])))),
            '29':dict(**r,min_loss=float(abs(np.diff(np.array(r['filled']),axis=0)).sum()),
                      raw=z.tolist())}

if __name__=='__main__':
    if len(sys.argv) not in (1,3):
        raise SystemExit('python missing.py [records.csv LOCKED_COUNT]')
    print(json.dumps(run() if len(sys.argv)==1 else diagnose(read(sys.argv[1],int(sys.argv[2]))),
                     indent=2,allow_nan=False))
