"""Fixed joint event and simultaneous calibration bounds, synthetic M2.3."""
import json
import math
import numpy as np
import cvxpy as cp

SEED = 132803
X = np.array([[0,1],[1,0]],complex)
Q = np.diag([0.,1.])
I = np.eye(2)


def ev(a, b):
    return float(np.trace(a @ b).real)


def top(a):
    return float(np.linalg.eigvalsh(a)[-1])


def solve(e, fs, eps, qop, q, solver='SCS'):
    """qop is a nontrivial leakage projector. All fs are Hermitian."""
    d = len(e)
    eps = np.asarray(eps, dtype=float)
    if eps.shape != (len(fs),) or not len(fs) or not np.all(eps > 0) or not 0 < q <= 1:
        raise ValueError("need positive tolerances")
    for a in [e,qop,*fs]:
        if a.shape != (d,d) or not np.allclose(a,a.conj().T,atol=1e-12,rtol=0):
            raise ValueError("invalid Hermitian matrix")
    if top(e)>1+1e-10 or top(-e)>1e-10 or not np.allclose(qop@qop,qop) or not 0 < round(np.trace(qop).real) < d:
        raise ValueError("invalid event or projector")
    opts = (dict(tol_gap_abs=1e-9,tol_gap_rel=1e-9,tol_feas=1e-9)
            if solver=='CLARABEL' else dict(eps=1e-9,max_iters=50000))

    def run(obj, constraints):
        prob = cp.Problem(obj, constraints)
        prob.solve(solver=solver, **opts)
        if prob.status != cp.OPTIMAL:
            raise RuntimeError((solver,prob.status))
        return float(prob.value)

    r,s = [cp.Variable((d,d),hermitian=True) for _ in range(2)]
    def tr(a,b):
        return cp.real(cp.trace(a@b))
    constraints = [g for a in (r,s) for g in (a >> 0,cp.trace(a)==1,tr(qop,a)<=q)]
    constraints += [cp.abs(tr(f,r-s))<=t for f,t in zip(fs,eps)]
    primal = run(cp.Maximize(tr(e,r-s)),constraints)

    # Clip, normalize, then mix both states with the same zero-leakage state.
    def clean(a):
        w,v = np.linalg.eigh(a)
        w = np.maximum(w,0)
        return (v*(w/w.sum())) @ v.conj().T
    a,b = clean(r.value),clean(s.value)
    ratios = [ev(qop,u)/q for u in (a,b)]
    ratios += [abs(ev(f,a-b))/t for f,t in zip(fs,eps)]
    scale = (1-1e-11)/max(1.,*ratios)
    p = np.eye(d)-qop
    a,b = [scale*u+(1-scale)*p/np.trace(p) for u in (a,b)]
    lower = ev(e,a-b)
    violation = max(0.,*[v for u in (a,b) for v in
                         (top(-u), abs(np.trace(u)-1), ev(qop,u)-q)],
                    *[abs(ev(f,a-b))-t for f,t in zip(fs,eps)])

    # Independent epigraph formulation of the spectral dual.
    y = cp.Variable(len(fs))
    t = cp.Variable(2,nonneg=True)
    z = cp.Variable(2)
    h = e-sum(yi*f for yi,f in zip(y,fs))
    dual = run(cp.Minimize(eps@cp.abs(y)+q*cp.sum(t)+cp.sum(z)),
               [z[j]*np.eye(d)+t[j]*qop-sign*h >> 0 for j,sign in enumerate([1,-1])])
    y,t = y.value,np.maximum(t.value,0)
    h = e-sum(yi*f for yi,f in zip(y,fs))
    upper = float(eps@abs(y)+q*t.sum()+top(h-t[0]*qop)+top(-h-t[1]*qop))
    return dict(primal=primal,dual=dual,lower=lower,upper=upper,gap=upper-lower,
                violation=float(violation),weights=y.tolist(),penalties=t.tolist())


def tilted(a):
    return (1-math.cos(a))*I/2+math.cos(a)*Q+math.sin(a)*X/2


def example_cases():
    a = math.radians(5)
    q, u, v = .01, .003, .01
    f = lambda p: math.sqrt(p*(1-p))
    c,s = math.cos(a),math.sin(a)
    return {
        "phase": ((I+X)/2,[Q],[u],Q,.0001,2*f(.0001)),
        "tilt": (tilted(a),[Q],[u],Q,q,c*u+s*(f(q)+f(q-u))),
        "extra_X": (tilted(a),[Q,X/2],[u,v],Q,q,c*u+s*v),
        "hidden": (np.kron(I,(I+X)/2),[np.kron(Q,I),np.kron(X/2,I)],
                   [u,v],np.kron(Q,I),q,1.),
    }


def random_cases():
    rng = np.random.default_rng(SEED)
    for d in (3,4,6,8):
        def projector():
            v = rng.normal(size=d)+1j*rng.normal(size=d)
            return np.outer(v,v.conj())/np.vdot(v,v)
        fs = [projector() for _ in range(4)]
        e = .65*fs[0]+.35*projector()
        yield str(d), (e,fs,[.004,.008,.02,.01],np.diag([0.]*(d-1)+[1.]),.03)


def study():
    out = {}
    for name, case in example_cases().items():
        out[name] = dict(exact=case[-1],**solve(*case[:-1]))
    for name,case in random_cases():
        out['dim_'+name] = solve(*case)
    a = math.radians(5)
    return dict(seed=SEED,cases=out,
                separate_bound=.003*math.cos(a)+2*math.sin(a)*math.sqrt(.01*.99),
                x_limit=(.005-.003*math.cos(a))/math.sin(a))


if __name__ == "__main__":
    print(json.dumps(study(),indent=2,allow_nan=False))
