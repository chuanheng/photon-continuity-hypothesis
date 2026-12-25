"""M24. Optical count reanalysis and separate conditional reset design."""
import json,sys,os
from pathlib import Path
from math import exp,log,sqrt,ceil
import numpy as np
here=Path(__file__).resolve().parent
seed=222400

def peres(a):
    r=np.asarray(a,dtype=float).transpose(1,0,2)
    if r.shape[0]!=8 or not np.isfinite(r).all(): raise ValueError('settings')
    x=r[[1,2,4]]-r[0]
    if np.min(x)<=0: raise ValueError('nonpositive net single path')
    y=r[[3,6,5]]-r[0]-x-np.roll(x,-1,axis=0)
    t=y/(2*np.sqrt(x*np.roll(x,-1,axis=0)))
    if np.any(abs(y).sum(0)==0):raise ValueError('zero normalization')
    return (t*t).sum(0)-2*t.prod(0)-1,(r[7]-r[0]-x.sum(0)-y.sum(0))/abs(y).sum(0)

def summarize(data):
    def summary(x):
        return dict(mean=x.mean(0).tolist(),sem=(x.std(0,ddof=1)/sqrt(len(x))).tolist())
    out={}
    for name in ('raw','minus_accidentals'):
        f,k=peres(data[name])
        out[name]=dict(Fminus1=summary(f),kappa=summary(k))
    out['thermal_mV']={key:summary(np.asarray(b)@np.array([-500.,500.,500.,-500.])) for key,b in data['thermal'].items()}
    # Exploratory history diagnostic. Condition on current 7 position.
    order=np.asarray(data['order'])
    n=len(order)
    pos=np.argmax(order==7,1)
    prev=order[np.arange(n),pos-1]
    y=np.asarray(data['raw'])[:,7,1]/15000000
    rng=np.random.default_rng(seed)
    B=9999
    stats=np.zeros(B+1)
    sxx=0
    for j in range(1,8):
        take=pos==j
        x=np.array([int(v).bit_count() for v in prev[take]],float)
        x-=x.mean()
        sxx+=x@x
        v=y[take]-y[take].mean()
        stats[0]+=x@v
        stats[1:]+=rng.permuted(np.tile(x,(B,1)),axis=1)@v
    out['order_screen']=dict(n=int(sum(pos>0)),slope=float(stats[0]/sxx),
                              p=float(np.mean(abs(stats)>=abs(stats[0])-1e-15)))
    return out

def loop(j,eta=.9,T=.5):
    if type(j)!=int or j<1 or not 0<=eta<=1 or not 0<=T<=1: raise ValueError('loop')
    return (1-T)**2*eta*(T*eta)**(j-1)

def spin(t,tau=27.6,F=.88):
    if not t>=5.6 or not tau>0 or not .5<=F<=1:raise ValueError('spin')
    return (2*F-1)*exp(-(t-5.6)/tau)

def bound(p0,p1,bridge=0.,gate=0.):
    if not all(0<=v<=1 for v in (p0,p1,bridge,gate)):raise ValueError('budget')
    return min(1.,sqrt(p0)+sqrt(p1)+bridge+gate)

def audit(rows,n,B):
    # columns: yes, no, no click, detector failure, missing record
    r=np.asarray(rows)
    if r.shape!=(2,5) or r.dtype.kind not in 'iu' or r.min()<0 or r.max()>10**12 or not 0<=B<=1:
        raise ValueError('table')
    if type(n)!=int or n<=0 or (r.sum(1)!=n).any():raise ValueError('roster')
    lo=r[:,0]/n
    hi=lo+r[:,4]/n
    gap=max(0.,float(lo[0]-hi[1]),float(lo[1]-hi[0]))
    radius=sqrt(log(2/.008)/n)
    return dict(gap=gap,radius=radius,margin=gap-radius-B)

def ordinary(c):
    if not 0<=c<=1:raise ValueError('coupling')
    # H writes |0> or |1> into a material register; depolarization then lossy Z read.
    I=np.eye(2)
    effect=.08*np.diag([1.,0])
    probs=[np.trace(effect@(c*np.outer(v,v)+(1-c)*I/2)) for v in I]
    return float(abs(probs[0]-probs[1]))

def run():
    source=os.getenv('H24')
    if source:
        from extract import extract
        measured=summarize(extract(source))
    else: measured=json.loads((here/'measured.json').read_text())
    old=json.loads((here.parent/'m23/external.json').read_text())
    a,b,h,u,v=old['channels']
    # mutually exclusive event categories, no unobserved overlaps imposed by data
    z=np.array([a,b,h-a-b,u-a,v-b],dtype=np.int64)
    W=np.array([[1,0,0,0,0,0],[0,1,0,0,0,0],[1,1,1,0,0,0],[1,0,0,1,0,0],[0,1,0,0,1,0]])
    B=bound(1e-6,1e-6,.0004,.0006)
    N=1000000
    ex=[[108000,120000,770000,1500,500],[100000,120000,778000,1500,500]]
    parity=np.array([[.5,0,0,.5],[0,.5,.5,0]]).reshape(2,2,2)
    p=1e-6
    psi=np.array([[sqrt(1-p),sqrt(p)],[sqrt(1-p),-sqrt(p)]])
    effect=np.array([1.,1.])/sqrt(2)
    return {'68':measured['raw'],'69':dict(thermal=measured['thermal_mV'],alternative=measured['minus_accidentals']),
            '70':measured['order_screen'],
            '71':dict(tail=[loop(i) for i in (1,2,5,10)],mass=sum(loop(i) for i in range(1,101)),cut=loop(1,0)),
            '72':dict(normalized={str(t):spin(t) for t in (5.6,27.6,42)},example_at_8pct=.08*spin(5.6)),
            '73':dict(marginal=parity.sum(1).tolist(),joint_TV=float(abs(parity[0]-parity[1]).sum()/2),
                      coherent_gap=float(abs(np.diff((psi@effect)**2)[0])),B=B),
            '74':dict(latent=z.tolist(),visible=[(W@np.r_[z,i]).tolist() for i in (0,z.sum())],
                      rates=[(a+b)/int(z.sum())/m for m in (1,2)]),
            '75':dict(records=ex,**audit(ex,N,B),postselected=[9/10,9/90],full=[9/100,9/100]),
            '76':dict(critical=B+sqrt(log(250)/N),power90=B+(sqrt(log(250))+sqrt(log(10)))/sqrt(N),
                      per_arm_for_01=ceil(((sqrt(log(250))+sqrt(log(10)))/(.01-B))**2)),
            '77':dict(couplings=[0.,.001,.01,.1],signal=[.08*c for c in [0.,.001,.01,.1]],
                      ordinary_alias=[ordinary(c) for c in [0.,.001,.01,.1]])}
if __name__=='__main__': print(json.dumps(run(),indent=2,allow_nan=False))
