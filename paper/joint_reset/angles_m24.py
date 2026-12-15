"""Two optical modes, unknown shared angles or measured angle strata. Radians."""
import json
from math import sin, cos, sqrt, radians, degrees, asin, atan2
import numpy as np
import cvxpy as cp

Q = np.diag([0., 1.])
X = np.array([[0.,1.],[1.,0.]])
Y = np.array([[0.,-1j],[1j,0.]])
U,V,W,CAP,TARGET = .003,.01,.01,.01,.005
A0,A1,B = map(radians,(4,6,5))
SEED = 132804


def f(p):
    return sqrt(p*(1-p))


R = f(CAP)+f(CAP-U)
H = sqrt(R**2-V**2)


def effect(a,b,t):
    return (1-cos(a))*np.eye(2)/2 + cos(a)*Q + sin(a)*(cos(b)*X+t*sin(b)*Y)/2


def rho(p,x,y):
    return np.array([[1-p,x-1j*y],[x+1j*y,p]])


def formula(a=A1,b=B,w=None):
    """Exact for a shared angle, uniform sign bins, and the stated tolerances."""
    if not (A0<=a<=A1 and 0<=b<=B and (w is None or 0<=w<=H)):
        raise ValueError('outside proved domain')
    return U*cos(a)+sin(a)*(V*cos(b)+(H if w is None else w)*sin(b))


def robust(w=None):
    """Max over common a in [4,6] deg and common magnitude b in [0,5] deg."""
    return formula(A1,min(B,atan2(H if w is None else w,V)),w)


def threshold():
    g = (TARGET-U*cos(A1))/sin(A1)
    return dict(sufficient_polar_radius_deg=degrees((TARGET-robust(W))/(sin(A1)+2*f(CAP))),
                phase_degrees=degrees(asin(g/R)-asin(V/R)),
                signed_y=(g-V*cos(B))/sin(B))


def witness(w=None):
    """Rows indexed by history j, columns by phase sign t=-1,+1."""
    h = H if w is None else w
    return [[rho(p,(-1)**j*f(p)*V/R,t*(-1)**j*f(p)*h/R)
             for t in (-1,1)] for j,p in enumerate((CAP,CAP-U))]


def drift_witness(a):
    # Same angle histograms, opposite coupling to X coherence.
    s = 1 if a==A1 else -1
    return [[rho(CAP,s*.095,0)]*2, [rho(CAP-U,-s*.08,0)]*2]


def contrast(rows,a,b):
    return sum(np.trace(effect(a,b,t)@(r-s)).real/2
               for t,r,s in zip((-1,1),*rows))


def direct(angles,b,mode,solver='CLARABEL',w=W):
    """Explicit conditional density matrices. Equal weights for each (a,t)."""
    if mode not in ('pooled','paired','stratified') or not angles:
        raise ValueError('check design')
    cons, blocks = [], []
    tr = lambda f,r: cp.real(cp.trace(f@r))
    for a in angles:
        vals = []
        for t in (-1,1):
            r,s = (cp.Variable((2,2),hermitian=True) for _ in range(2))
            cons.extend([r >> 0,s >> 0,cp.trace(r)==1,cp.trace(s)==1])
            d = r-s
            vals.append(cp.hstack([tr(Q,r),tr(Q,s),tr(X/2,d),tr(Y/2,d),
                                   tr(t*Y/2,d),tr(effect(a,b,t),d)]))
        blocks.append(sum(vals)/2)
    avg = sum(blocks)/len(blocks)
    for row in (blocks if mode=='stratified' else [avg]):
        cons.extend([row[0]<=CAP,row[1]<=CAP,cp.abs(row[0]-row[1])<=U,
                     cp.abs(row[2])<=V,cp.abs(row[3])<=W])
        if mode!='pooled':
            cons.append(cp.abs(row[4])<=w)
    prob = cp.Problem(cp.Maximize(avg[5]),cons)
    opts = (dict(tol_gap_abs=1e-9,tol_gap_rel=1e-9,tol_feas=1e-9)
            if solver=='CLARABEL' else dict(eps=1e-9,max_iters=200000))
    prob.solve(solver=solver,**opts)
    if prob.status!=cp.OPTIMAL:
        raise RuntimeError((solver,prob.status))
    return dict(value=float(prob.value),max_violation=max(float(np.max(c.violation()))
                for c in cons))


def calibration():
    """Eight means, six pools of N shots. Y and signed Y reuse the same data."""
    rng = np.random.default_rng(SEED+1)
    n, alpha = 2_000_000,.025
    counts = np.array([[rng.binomial(n//2,[.007,.5+(-1)**j*.0025,.5+t*(-1)**j*.002])
                        for t in (-1,1)] for j in (0,1)])
    est = counts.sum(axis=1)/n
    signed = (counts[:,1,2]-counts[:,0,2])/n
    r = sqrt(np.log(16/alpha)/(2*n))
    upper = [est[:,0].max()+r,*list(np.abs(est[0]-est[1])+2*r),
             abs(signed[0]-signed[1])+2*r]
    return dict(seed=SEED+1,alpha=alpha,n_per_basis_history=n,
                order="history 0,1 / t -1,+1 / Q,X+,Y+",counts=counts.tolist(),
                radius=float(r),upper=dict(zip(['cap','u','v','abs_y','signed_y'],upper)),
                pass_all=bool(np.all(np.array(upper)<=[CAP,U,V,W,W])))


def study():
    cases = {}
    for name,angles,b,mode,exact in [
        ('nominal',[radians(5)],0,'pooled',formula(radians(5),0)),
        ('pooled',[A1],B,'pooled',robust()),
        ('paired',[A1],B,'paired',robust(W)),
        ('varying_pooled_pair',[A0,A1],B,'paired',None),
        ('varying_stratified',[A0,A1],B,'stratified',
         sum(formula(a,B,W) for a in (A0,A1))/2)]:
        cases[name]=dict(exact=exact,**{s:direct(angles,b,mode,s)
                                         for s in ('CLARABEL','SCS')})
    # Stress-test by independently sampling the angle rectangle.
    rng = np.random.default_rng(SEED)
    a,b = rng.uniform([A0,0],[A1,B],(10000,2)).T
    checks={}
    for name,h in [('pooled',H),('paired',W)]:
        checks[name]=float(np.max(U*np.cos(a)+np.sin(a)*(V*np.cos(b)+h*np.sin(b))))
    return dict(calibration=calibration(),seed=SEED,random_angle_pairs=len(a),sample_max=checks,
                thresholds=threshold(),cases=cases,
                drift_witness=float(sum(contrast(drift_witness(a),a,B)
                                        for a in (A0,A1))/2))


if __name__=='__main__':
    print(json.dumps(study(),indent=2,allow_nan=False))
