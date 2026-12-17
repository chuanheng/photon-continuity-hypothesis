"""M5. Deterministic domain checks, conic comparison, fixed-seed design studies."""
import json, platform
from fractions import Fraction as F
from math import hypot, sqrt, log
import numpy as np
import scipy
from scipy.stats import binom, beta
from scipy.optimize import brentq
import cvxpy as cp
import clarabel

C,S,V,W = F(399,401),F(40,401),F(264,265),F(23,265)
A,E,T = F(5,101),F(1,20),F(1,200)
P = (F(1,101)+F(11,2500), F(1,101))
BASE,K = C*(P[0]-P[1]), S*W
L=hypot(float(V-1),float(W))
J=float(S)*L
RATIO=float(W)/L
SEED,REPS=150501,20000


def split(j,model):
    if model=='independent':
        return E*P[j], -E*A/(1-2*E)
    if model=='dependent':
        return E/10, -E/4
    raise ValueError(model)


def witness(model):
    det=[]
    bs=[]
    for j,p in enumerate(P):
        d,b=split(j,model)
        det.append([d*(E-d)-b*b,(p-d)*(1-E-p+d)-(A-b)**2])
        bs.append(b)
    D=BASE+K*(A-sum(bs))
    return dict(det=[[str(x) for x in pair] for pair in det],contrast=str(D),
                D=float(D),joint_mean=float(sum(bs))*RATIO)


def disk(j,e):
    if not 0<=e<=1:
        raise ValueError('probability')
    a=float(A)*RATIO
    z=hypot(float(P[j])-.5,float(A)*float(V-1)/L)
    r,s=e/2,(1-e)/2
    h=hypot(a,z)
    candidates=[]
    for sign in [-1,1]:
        if hypot(sign*r-a,z)<=s+1e-14:
            candidates.append(sign*r)
        if hypot(a+sign*s,z)<=r+1e-14:
            candidates.append(a+sign*s)
    if abs(r-s)<=h<=r+s:
        along=(r*r-s*s+h*h)/(2*h)
        perp=sqrt(max(0,r*r-along*along))
        candidates.extend([(a*along+sign*z*perp)/h for sign in [-1,1]])
    return min(candidates),max(candidates)


def bounds(e):
    limits=[disk(j,e) for j in (0,1)]
    return [float(BASE+K*A)-J*sum(x[i] for x in limits) for i in (1,0)]


def conic(e):
    # No symmetry reduction. Real Bloch coordinates (x,y,z) for each mismatch block.
    # The 8 rows are indexed by history, sign and log.
    m=cp.Variable((8,3))
    constraints=[]
    target=0
    for row,(j,t,l) in enumerate((j,t,l) for j in (0,1) for t in (-1,1) for l in (0,1)):
        total=np.array([0.,float(A)*(-1)**j*t*(2*l-1),float(P[j])-.5])
        for i in (0,1):
            vec,mass=(m[row],e) if i!=l else (total-m[row],1-e)
            constraints.append(cp.norm(vec)<=mass/2)
            target+=(-1)**j/4*(.5*mass+float(C)*vec[2]+float(S)*(
                (float(V) if i else 1)*vec[0]+t*i*float(W)*vec[1]))
    vals=[]
    for sense in [cp.Minimize,cp.Maximize]:
        prob=cp.Problem(sense(target),constraints)
        prob.solve(solver='CLARABEL',tol_gap_abs=1e-9,tol_feas=1e-9,tol_gap_rel=1e-9)
        if prob.status!='optimal':
            raise ArithmeticError(prob.status)
        vals.append(float(prob.value))
    return vals


def boundary():
    # Upper endpoint is concave in e by convex mixing of feasible blocks.
    # It starts below T and ends above T on this bracket.
    return brentq(lambda e: bounds(e)[1]-float(T),0,.05,xtol=1e-14)


def score_study(rng,model):
    # On each gate use the tilted Pauli outcome times the logged sign, direction, history
    # sign and mismatch indicator. Values are -1,0,1.
    mu=witness(model)['joint_mean']
    n=4000000
    err=float(E)
    hits=rng.multinomial(n,[(err-mu)/2,1-err,(err+mu)/2],size=REPS)
    values=(hits[:,2]-hits[:,0])/n
    rad=sqrt(2*log(2/.01)/n)
    ds=float(BASE+K*A)-J*values
    return dict(n=n,radius=rad,D_radius=J*rad,
                miss=int(np.sum(abs(values-mu)>rad)),
                below=int(np.sum(abs(ds)+J*rad<float(T))),
                above=int(np.sum(ds-J*rad>float(T))))


def falsification(rng):
    # Separate randomized-history test. Synthetic design, no physical calibration.
    n=2000000
    g,b,alpha=.006,.002,.01
    p0=(1+g-b)/2
    cut=int(binom.ppf(alpha,n,p0))-1
    out=[]
    for d in (g-b, b, 0.,-b):
        p=(1+d)/2
        out.append(dict(D=d,exact=float(binom.cdf(cut,n,p)),
                        rejected=int((rng.binomial(n,p,REPS)<=cut).sum())))
    upper=2*float(beta.ppf(1-alpha,n//2+1,n//2))-1
    return dict(n=n,cut=cut,balanced_example_upper=upper,
                balanced_product_upper=upper+b,next_size=float(binom.cdf(cut+1,n,p0)),
                minimum=g,cancellation=b,alpha=alpha,points=out)


def run():
    rng=np.random.default_rng(SEED)
    grid=[]
    for rate in (.01,.025,.04,.05,.08,.15,.25,.5):
        analytic=bounds(rate)
        check=conic(rate)
        grid.append(dict(rate=rate,analytic=analytic,conic=check,
                         error=max(abs(x-y) for x,y in zip(analytic,check))))
    return dict(versions=[platform.python_version(),np.__version__,scipy.__version__,
                          cp.__version__,clarabel.__version__],
                seed=SEED,repetitions=REPS,threshold=boundary(),checks=grid,
                cases={m:dict(**witness(m),simulation=score_study(rng,m))
                       for m in ('independent','dependent')},
                exclusion=falsification(rng))


if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))
