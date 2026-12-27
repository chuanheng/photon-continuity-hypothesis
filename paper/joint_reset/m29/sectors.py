"""M29. Probabilities per scheduled slot. No experimental inputs bundled."""
import json
from math import sqrt, log, ceil, asin, sin, isclose
import numpy as np

def bound(p,a=0,coherent=True):
    if not (0<=p<=1 and 0<=a<=1):
        raise ValueError('probabilities')
    if not coherent:
        return a*(1-p)+p
    if p>=(1-a)/2:
        return 1.
    return a*(1-2*p)+2*sqrt((1-a*a)*p*(1-p))

def witness(p,a):
    if p==0 or p<(1-a)/2:
        b=sqrt(1-a*a)
        return np.array([[a,b],[b,-a]])
    u=np.array([sqrt(p),-sqrt(1-p)])
    return np.eye(2)-(1-a)/p*np.outer(u,u)

def limit(t,a,coherent):
    if not 0<=a<=t<1:
        raise ValueError('unavailable budget')
    return sin((asin(t)-asin(a))/2)**2 if coherent else (t-a)/(1-a)

def slots(m,sham=False,t=.0006):
    if m not in (1,6) or t<=0:
        raise ValueError
    n=ceil((1+sham)*(3 if m==6 else 1)*log(4*m/.001)/t**2)
    return dict(each=n,total=4*(1+sham)*m*n)

def sectors(w,a0,a1,q,extra=0):
    if len(w)!=3 or min(w)<0 or not isclose(sum(w),1,abs_tol=1e-14,rel_tol=0) or not (0<=a0<=1 and 0<=extra<=1):
        raise ValueError
    return min(1,w[0]*a0+w[1]*bound(q,a1)+w[2]+extra)

def direct(rows,n,extra):
    # matched probe, two orders x two histories x (hit, non-hit, missing)
    x=np.asarray(rows)
    if type(n)!=int or n<1 or x.shape!=(2,2,3) or x.dtype.kind not in 'iu' or x.min()<0 or not (x.astype(object).sum(2)==n).all() or not 0<=extra<=1:
        raise ValueError
    d=(x[:,0,0].astype(float)-x[:,1,0])/n
    r=sqrt(log(4/.001)/n)+extra
    return np.column_stack([np.maximum(-1,d-x[:,1,2]/n-r),np.minimum(1,d+x[:,0,2]/n+r)]).tolist()

def phase(k,d):
    return float(abs(np.exp(2j*np.pi*d*np.arange(k)/k).mean()))

def run():
    rng=np.random.default_rng(222900)
    a=.0002
    grid=[10.**-j for j in range(12,1,-1)]
    p=1e-6
    x=np.array([sqrt(1-p),sqrt(p)])
    A=witness(p,0)
    n=100000000
    rows=[[[11000000,89000000,0],[9000000,91000000,0]],
          [[11000000,88990000,10000],[9000000,91000000,0]]]
    defects=[]
    for z,b in rng.random((1000,2)):
        v=np.sqrt([1-z,z])
        defects.append(abs(v@witness(z,b)@v-bound(z,b)))
    return {'v15.18':dict(main=.115-.09,bias=(.115+.105-.09-.09)/2,theta=(.115+.09-.105-.09)/2),
            'v15.19':{str(m):[slots(m),slots(m,True)] for m in (1,6)},
            'v15.20':dict(calibrated=sectors([.9,.0999,.0001],.0001,a,0),unmeasured=sectors([.9,.0999,.0001],1,a,0)),
            'v15.21':dict(single=float(x@A@x/2),contrast=float(x@A@x),mixture=float(np.diag(A)@(x*x))),
            'v15.22':dict(max_attainment_error=float(max(defects)),saturated=bound(.9,a)),
            'v15.23':[dict(p=z,ideal=bound(z),mixed=bound(z,a,False),coherent=bound(z,a)) for z in grid],
            'v15.24':[dict(a=b,coherent=limit(.0006,b,True),mixed=limit(.0006,b,False)) for b in (0,a)],
            'v15.25':{str(k):[phase(k,d) for d in range(5)] for k in (2,3,4)},
            'v15.26':[dict(q=q,total=sectors([.9,.0999,.0001],.0001,a,q,.0001)) for q in (1e-6,1e-5)],
            'v15.27':direct(rows,n,.0001)}

if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))
