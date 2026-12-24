"""Frozen M17 direction, M19 drift, adversarial post-readout loss. Synthetic replay."""
import sys, json
from pathlib import Path
from math import sqrt, log
import numpy as np
from scipy.stats import beta
from missing import read, run as old
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'m19'))
from angle import slopes, rad, sample

def weights(deg):
    if not 0<=deg<=90:
        raise ValueError('degrees')
    w=slopes(deg*rad)
    return np.vstack((w,w.max(0)))

def lower(k,n,alpha=.004):
    if not 0<=k<=n or not n or not 0<alpha<1:
        raise ValueError('binomial')
    return 0. if k==0 else float(beta.ppf(alpha,k,n-k+1))

def bounds(count,deg,delta=.00015):
    c=np.asarray(count)
    if (c.shape!=(2,3,3) or c.dtype.kind not in 'ui' or c.min()<0
        or c.max()>10**14 or not 0<=delta<=1):
        raise ValueError('counts or TV')
    x,z=c
    nx,nz=int(x.sum()),int(z.sum())
    if min(nx,nz)<=0:
        raise ValueError('empty basis')
    k=int(x[0].sum())
    w=weights(deg)
    bottom=2*lower(k,nx)-1
    top=float((z*w).sum()/nz+np.ptp(w)*sqrt(log(250)/(2*nz)))
    width=float(2+np.ptp(w))
    return dict(low=bottom,high=top,critical_tv=(bottom-top)/width,
                margin=bottom-top-delta*width)

def design():
    t=sample()
    c=np.zeros((2,3,3),dtype=int)
    # X polarization was not tabulated. Column 0 is a dummy; X uses row sums only.
    c[0,:2,0]=t['x']
    c[1,:2]=t['z']
    return c

def hide(c,i,j,k):
    if not 0<=k<=c[1,i,j] or i not in (0,1):
        raise ValueError('hidden count')
    d=c.copy()
    d[1,i,j]-=k
    d[1,2,j]+=k
    return d

def run():
    c=design()
    d=c.copy()
    d[1]=np.rint(np.array(old()['29']['raw'])*150*130000).astype(int)
    v=weights(1)
    penalties=(v[2]-v[:2])
    i,j=map(int,np.unravel_index(penalties.argmax(),penalties.shape))
    n=int(c[1].sum())
    k=int(bounds(c,1)['margin']*n/penalties.max())+1
    q=hide(c,i,j,10000)
    q[0,0,0]-=2000
    q[0,2,0]+=2000
    return {'30':bounds(read(Path(__file__).with_name('fixture.csv'),6),1),
            '31':{str(t):bounds(c,t) for t in (0,1,2,3)},
            '32':dict(all_plus_1000=lower(1000,1000),miss_100=lower(900,1000)),
            '33':dict(counter=bounds(d,0),penalties=penalties.tolist()),
            '34':dict(row=i,col=j,first=k,rate=k/n,before=bounds(hide(c,i,j,k-1),1)['margin'],
                      after=bounds(hide(c,i,j,k),1)['margin']),
            '35':dict(combined=bounds(q,1),relaxed=bounds(q,1,.001)),
            '36':dict(benign=bounds(hide(c,0,2,k),1),adverse=bounds(hide(c,i,j,k),1)),
            '37':dict(zero_failures={str(n):1-.002**(1/n) for n in (10000,50000,100000)})}

if __name__=='__main__':
    if len(sys.argv) not in (1,6):
        sys.exit('robust.py [file.csv locked_n degrees tv iid-fixed]')
    if len(sys.argv)>1 and sys.argv[5]!='iid-fixed':
        sys.exit('requires fixed independent design')
    print(json.dumps(run() if len(sys.argv)==1 else bounds(read(sys.argv[1],int(sys.argv[2])),
                     float(sys.argv[3]),float(sys.argv[4])),indent=2,allow_nan=False))
