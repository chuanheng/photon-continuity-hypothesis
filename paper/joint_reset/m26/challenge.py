"""M26. Fixed calibrated marginal failure rates. q is joint failure in D."""
import sys,json,itertools
from pathlib import Path
from math import log,sqrt,ceil,expm1
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'m25'))
from factorial import design,beta,intercept
seed=222600

def mix(r,s,q):
    if not (0<=r<1 and 0<=s<1 and max(0.,r+s-1)<=q<=min(r,s)):
        raise ValueError('infeasible joint')
    return np.array([[1,0,0,0],[r,1-r,0,0],[s,0,1-s,0],
                     [q,s-q,r-q,1-r-s+q]],float)

def weights(r,s,q):
    M=mix(r,s,q)
    if M[3,3]<1e-12:raise ValueError('both-cleared stratum absent or unstable')
    return np.linalg.solve(M.T,[0,0,0,1])

def limits(d,r,s,Q,err=0.):
    # conservative box; physical constraints checked separately on exact examples
    d=np.asarray(d,float)
    if d.shape!=(4,) or not np.all(abs(d)<=1) or not 0<=err<=2 or len(Q)!=2 or Q[0]>Q[1]:
        raise ValueError('domain')
    ends=[]
    for q in Q:
        w=weights(r,s,q)
        ends.extend([float(w@d+x*err*abs(w).sum()) for x in (-1,1)])
    return [min(ends),max(ends)]

def band(n,unknown=0.):
    if type(n)!=int or n<=0 or not 0<=unknown<=1:raise ValueError('sample')
    return sqrt(log(1250)/n)+unknown

def hold(d,E,r,x,err):
    if not 0<=r<=x<=1 or r==1 or not 0<=err<=2 or not abs(E)<=1:raise ValueError('dose')
    t=(x-r)/(1-r)
    pred=t*d[0]+(1-t)*d[1]
    return dict(pred=float(pred),gap=float(E-pred),lower=float(abs(E-pred)-2*err))

def five(counts,n,r,s,Q,x):
    a=np.asarray(counts)
    if (type(n)!=int or not 0<n<=10**12 or a.shape!=(5,2,5) or a.dtype.kind not in 'ui'
        or a.min()<0 or a.max()>n or not np.all(a.sum(2)==n)):
        raise ValueError('locked enrollment')
    d=(a[:,0,0].astype(float)-a[:,1,0])/n
    h=band(n,float(a[:,:,4].max())/n)
    return dict(radius=h,baseline=limits(d[:4],r,s,Q,h),holdout=hold(d,d[-1],r,x,h))

def run():
    r,s=.1,.2
    latent=design(0,0)@beta
    d=mix(r,s,.02)@latent
    Q=[0,.1]
    b=limits(d,r,s,Q)
    h=band(2000000,.0005)
    rng=np.random.default_rng(seed)
    samples=[float(weights(r,s,q)@(d+rng.uniform(-h,h,4))) for q in rng.uniform(*Q,1000)]
    refit=[]
    for q in Q:
        M=mix(r,s,q)
        y=np.linalg.solve(M,d)
        refit.append(dict(levels=y.tolist(),error=float(max(abs(M@y-d)))))
    # exact singular case using binary fractions
    S=mix(.5,.5,0)
    u=latent.copy()
    u[3]=.5
    E=.045
    # explicit zero-at-three-levels cubic with nonzero extrapolated endpoint
    def perturb(x):return -.1*(x-r)*(x-.5)*(x-1)
    # only slots in D, perfect per-slot labels, independent Bernoulli failure
    m=1000
    upper=-expm1(log(.001)/m)
    # q>=.02 in generating example, so zero-test illustration uses separate q=0 design
    clean=mix(r,s,0)@latent
    return {'88':dict(latent=latent.tolist(),d=d.tolist(),joint=mix(r,s,.02)[3].tolist()),
            '89':dict(range=b,refits=refit,independent=weights(r,s,.02).tolist()),
            '90':dict(rank=int(np.linalg.matrix_rank(S)),difference=float(max(abs(S@latent-S@u))),
                      hidden=float(u[3]-latent[3])),
            '91':dict(radius=h,interval=limits(d,r,s,Q,h),samples=[min(samples),max(samples)],
                      injected=limits(d+.008,r,s,Q,h)),
            '92':dict(zero_upper=upper,wide=limits(clean,r,s,Q),narrow=limits(clean,r,s,[0,upper]),
                      shared_blind=.05+.95*(1-.02)**m),
            '93':dict(linear=hold(d,E,r,.5,h),shifted=hold(d,E+.006,r,.5,h)),
            '94':dict(at_knots=[perturb(x) for x in [r,.5,1]],at_zero=perturb(0),
                      at_quarter=perturb(.25),max_grid=max(abs(perturb(x)) for x in np.linspace(0,1,1001))),
            '95':dict(two_node=.5*.02*r,three_node=.6*r*.5/6,midpoint=.02*(.5-r)*.5/2),
            '96':dict(min_n=ceil(log(1250)/(.006/2-.0005)**2),
                      power90=ceil(((2*sqrt(log(1250))+sqrt(2*log(10)))/(.006-.002))**2)),
            '97':dict(true_D=float(d[-1]),biased=float(d[-1]+.004),E=hold(d,E,r,.5,h),
                      fitted=limits(d+[0,0,0,.004],r,s,Q))}
if __name__=='__main__': print(json.dumps(run() if len(sys.argv)==1 else five(**json.loads(Path(sys.argv[1]).read_text())),indent=2,allow_nan=False))
