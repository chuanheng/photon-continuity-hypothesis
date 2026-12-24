"""Offline SRS without replacement after fixed enrollment and immutable records."""
import sys,json
from pathlib import Path
from math import comb,log,exp
import numpy as np
from scipy.stats import hypergeom
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'m22'))
from budgeted import cap,threshold,raw,synthetic,C,lam
from stream import parse
seed=222300
N=2000000
risk=.001
base=.0001

def upper(n,m,k,alpha=risk):
    if any(type(i)!=int for i in (n,m,k)) or not 0<=k<=m<=n or n<=0 or not 0<alpha<1:
        raise ValueError('audit population')
    lo,hi=k,n-m+k
    while lo<hi:
        mid=(lo+hi+1)//2
        if hypergeom.cdf(k,n,mid,m)>=alpha:lo=mid
        else:hi=mid-1
    return lo

def budget(n,u,e=base):
    if not 0<=u<=n or not 0<=e<=.5:
        raise ValueError('bound')
    return (n-u)*e+u/2

def cost(n,u,e=base):
    return float(cap(n,n,budget(n,u,e),T=n*.00015))

def needed(n,u):
    if not 0<=u<n:
        raise ValueError('target')
    lo,hi=1,n
    while lo<hi:
        mid=(lo+hi)//2
        if hypergeom.pmf(0,n,u+1,mid)<risk:hi=mid
        else:lo=mid+1
    return lo

def tail0(n,m,K,s):
    if not 0<=s<=1 or not 0<=K<=n or not 0<=m<=n:
        raise ValueError('sensitivity')
    if s==0 or K==0 or m==0:return 1.
    j=np.arange(max(0,m+K-n),min(m,K)+1)
    p=hypergeom.pmf(j,n,K,m)
    return float((p@((1-s)**j))/p.sum())

def report(n,draw,flagged,blind=0,e=base):
    # blind is the size of a known unauditable stratum. Accessible roster is reindexed.
    if type(n)!=int or type(blind)!=int or not 0<=blind<n or not 0<=e<=.5:
        raise ValueError('roster')
    for a in (draw,flagged):
        if not isinstance(a,list) or any(type(i)!=int or not 1<=i<=n-blind for i in a) or len(a)!=len(set(a)):
            raise ValueError('slot')
    if not set(flagged)<=set(draw):
        raise ValueError('unsampled label')
    u=blind+upper(n-blind,len(draw),len(flagged))
    return dict(upper=u,A=budget(n,u,e),terminal_debit=cost(n,u,e))

def offline(file,n,draw,flagged,blind=0,e=base):
    a=parse(file,n)
    r=report(n,draw,flagged,blind,e)
    value=float(raw[a].sum()-r['terminal_debit'])
    return dict(**r,log_lower=value,margin=value-threshold)

def run():
    rng=np.random.default_rng(seed)
    g=float(synthetic()@raw)
    # threshold for positive expected terminal margin, fixed N
    lo,hi=0,N
    while lo<hi:
        mid=(lo+hi+1)//2
        if N*g-cost(N,mid)>threshold:lo=mid
        else:hi=mid-1
    m=needed(N,lo)
    K=lo+1
    a=rng.integers(0,2,100000)
    blindguess=rng.integers(0,2,len(a))
    out={'58':dict(epsilon=.003,guessed=.5015,converted=.003/2,
                    uniform_cost=cost(N,0,.0015),design_log=N*g),
         '59':dict(ones=int(a.sum()),independent=float(np.mean(a==blindguess)),copy=float(np.mean(a==a.copy()))),
         '60':{str(k):upper(N,10000,k) for k in (0,1,2,5,10)},
         '61':dict(max_flagged=lo,min_draw=m,at_limit=N*g-cost(N,lo)-threshold,
                   next_margin=N*g-cost(N,K)-threshold,
                   before=upper(N,m-1,0),after=upper(N,m,0)),
         '62':dict(burst=4000,systematic_miss=1-1/100,uniform_miss=float(hypergeom.pmf(0,N,4000,10000))),
         '63':{str(s):tail0(N,m,K,s) for s in (1.,.95,.8,.5,0.)},
         '64':dict(independent=tail0(N,m,K,.95),common=.05+.95*tail0(N,m,K,1.)),
         '65':{str(b):report(N,list(range(1,10001)),[],b) for b in (0,500,1000,2000)},
         '66':dict(audit=offline(Path(__file__).parents[1]/'m20/fixture.csv',6,[1,3,6],[3]),
                  synthetic_margin=N*g-cost(N,upper(N,10000,0))-threshold)}
    # exact finite-population coverage for all 81 possible totals
    failures=[sum(hypergeom.pmf(k,80,t,30) for k in range(31) if upper(80,30,k,.05)<t)
              for t in range(81)]
    T=rng.hypergeometric(K,N-K,m,50000)
    out['67']=dict(exact_max=float(max(failures)),worst=int(np.argmax(failures)),
                  misses=int((T==0).sum()),runs=len(T),theory=tail0(N,m,K,1.))
    return out

if __name__=='__main__':
    if len(sys.argv)==1: r=run()
    else:
        file,manifest=sys.argv[1:]
        r=offline(file,**json.loads(Path(manifest).read_text()))
    print(json.dumps(r,indent=2,allow_nan=False))
