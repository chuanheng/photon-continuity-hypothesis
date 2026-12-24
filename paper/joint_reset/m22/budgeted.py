"""Anytime budget for pathwise sums of conditional biases, fixed M21 weights."""
from pathlib import Path
import sys,json
from math import log,log1p,exp,ceil
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'m21'))
from stream import support,weights,rad,D,synthetic,threshold,plan,parse
seed=222200
lam=.16
w=weights(1)
score=np.r_[0.,-2.,-2.,1-w.ravel()]
raw=np.log1p(lam*score)
R=float(np.ptp(w))
C=float(2*max(max(support(0,1)),max(support(1,1))))
L=float(max(abs((w[:2]@D)[1]-(w[:2]@D)[0])/2))
# excess angle in radians pays L times excess: norm change in the Z component
# after optimizing orientation of X relative to Z.
def cap(t,N,A,H=0.,T=0.,prefix=False):
    if type(N)!=int or N<=0 or not 0<=A<=N/2 or not 0<=H<=N*np.pi/2 or not 0<=T<=N:
        raise ValueError('locked budget')
    t=np.asarray(t,dtype=float)
    if not np.all(np.isfinite(t)&(t>=1)&(t<=N)&(t==np.floor(t))):
        raise ValueError('prefix')
    f=t/N if prefix else 1.
    total=C*np.minimum(t/2,A*f)+L*np.minimum(t*np.pi/2,H*f)+max(2,R)*np.minimum(t,T*f)
    return t*np.log1p(lam*(total/t+1e-12))

def check(a,N,A,H=0.,T=0.,prefix=False):
    a=np.asarray(a)
    if a.ndim!=1 or not len(a) or a.dtype.kind not in 'iu' or a.min()<0 or a.max()>11:
        raise ValueError('codes')
    path=raw[a].cumsum()-cap(np.arange(1,len(a)+1),N,A,H,T,prefix)
    hits=np.flatnonzero(path>=threshold)
    return dict(end=float(path[-1]),peak=float(max(0,path.max())),first=int(hits[0]+1) if len(hits) else None)

def run():
    N=2000000
    K=4000
    A=K/2
    rng=np.random.default_rng(seed)
    # reveal fair setting for K slots; X+ or Z+ with second Pauli sector
    a=rng.choice([0,3,4],size=(256,K),p=[.5,1/6,1/3])
    # rest can use an independent fair basis and a control +X, erased polarization
    naive=plan()[1]
    hits=lambda l:int((np.cumsum(l[a],axis=1).max(1)>=threshold).sum())
    r=check(a[0],N,A)
    q=synthetic()
    g=float(q@raw)
    p=np.array([.5,1/6,1/3])
    b=float(p@score[[0,3,4]])
    null=float(max(support(.501,1)))
    f=float(p@naive[[0,3,4]])
    x=np.arange(1,K+1)
    limit=cap(x,N,A)
    t=np.linspace(0,1,501)
    incl=np.linspace(0,np.pi/2,101)
    u,v=w[:2]@D
    slack=[]
    for prob in t:
        d=(1-prob)*(v-u)/2
        off=-prob+(1-prob)*(1-(u+v)/2)
        h=np.maximum(0,incl-rad)
        val=off+np.hypot(prob*np.cos(incl[:,None]),abs(d)+prob*np.sin(incl[:,None]))
        slack.append(float(np.min(C*abs(prob-.5)+L*h[:,None]-val)))
    return {'48':dict(avg=A/N,front_hits=hits(naive),mean_log=f,reps=len(a),N=N,K=K),
            '49':dict(C=C,flat=null,chord=C*A/N,attained_mean=K*b/N),
            '50':dict(L=L,grid_min=min(slack),cost_01deg=L*.1*rad,TVcost=max(2,R)*.00015),
            '51':dict(example=r,corrected_hits=sum(check(row,N,A)["first"] is not None for row in a),pathwise_ceiling=float((raw.max()*x-limit).max()),at_K=float(limit[-1])),
            '52':dict(terminal=float(cap(N,N,A)),early=float(cap(K,N,A)),stronger=float(cap(K,N,A,prefix=True)),
                      wrong_hits=sum(check(row,N,A,prefix=True)['first'] is not None for row in a)),
            '53':dict(mixture_probability=.02,conditional_A=100000,revealed=200000,check_at=100000,expected_A=2000,
                      expected_violation_lower=.01999,conditional_failure_bound=exp(max(-600.,-2*100000*(float(p@raw[[0,3,4]])-(threshold+float(cap(100000,N,A)))/100000)**2/float(np.ptp(raw[[0,3,4]]))**2))),
            '54':dict(g=g,critical_avg_bias=float(np.expm1(g)/lam/C),
                      with_TV=float((np.expm1(g)/lam-2*.00015)/C)),
            '55':{str(B):float(N*g-cap(N,N,A,H=N*B*rad,T=N*.00015)) for B in [0,.01,.05,.1]},
            '56':dict(one_run=threshold,ten_restarts=log(1250),repeated_risk=1-.992**10),
            '57':dict(block_cap=float(cap(K,20000,20)),full_cap=float(limit[-1]),
                      equal_budget_first=check(a[0],20000,20)['first'])}

if __name__=='__main__':
    if len(sys.argv)==1:
        result=run()
    else:
        file,n,N,A,H,T=sys.argv[1:]
        result=check(parse(file,int(n)),int(N),float(A),float(H),float(T))
    print(json.dumps(result,indent=2,allow_nan=False))
