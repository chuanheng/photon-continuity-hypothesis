"""Independent checks of the phase-arc bound, in radians. No fitting to data."""
from math import radians, degrees, sin, cos, sqrt, hypot
import json
import numpy as np
import cvxpy as cp

Q, U, V, W, MAX, A, TARGET = .01, .003, .01, .01, radians(5), radians(6), .005
SEED = 132831


def f(p):
    return sqrt(p*(1-p))


def arc(limit=MAX):
    if not 0 <= limit <= MAX:
        raise ValueError("proof domain is [0,5] degrees")
    h = limit/2
    r = f(Q)+f(Q-U)
    m = V*cos(h)+W*sin(h)
    k = W*cos(h)-V*sin(h)
    z = sqrt(r*r-m*m)
    lam = cos(h)-sin(h)*m/z
    g = m*cos(h)+z*sin(h)
    return dict(radius=r, projection=m, normal=k, height=z, weight=(1+k/z)/2,
                multiplier=lam, transverse=g, bound=U*cos(A)+g*sin(A))


def construction(limit=MAX, polar=(A,A)):
    """Tuples of history, tag, phase magnitude, weight, Bloch density, event."""
    h = limit/2
    d = arc(limit)
    for j,p in enumerate((Q,Q-U)):
        a = polar[j]
        for sign,b,prob in ((-1,0,1-d['weight']),(1,limit,d['weight'])):
            direction = complex(cos(h),sin(h))*complex(d['projection'],sign*d['height'])
            z = (-1)**j*f(p)*direction/d["radius"]
            x,ty = z.real,z.imag
            for t in (-1,1):
                c = complex(x,t*ty)
                state = np.array([[1-p,c.conjugate()],[c,p]])
                ket = np.array([sin(a/2),np.exp(1j*t*b)*cos(a/2)])
                effect = np.outer(ket,ket.conj())
                yield j,t,b,prob/2,state,effect


def moments(rows):
    # columns mass, t, p, x, y, ty, Born probability
    out = np.zeros((2,7))
    for j,t,b,prob,r,e in rows:
        x,y = r[1,0].real,r[1,0].imag
        out[j] += prob*np.array([1,t,r[1,1].real,x,y,t*y,np.trace(r@e).real])
    return out


def optimize(levels, solver, limit=MAX):
    """Subnormalized real qubit blocks. Separate phase distributions allowed."""
    b = np.tile(np.linspace(0,limit,levels),2)
    t = np.repeat([-1.,1.],levels)
    cons, sums = [], []
    for _ in range(2):
        mass,p,x,y = cp.Variable((4,len(b)))
        cons.extend([cp.sum(mass)==1,t@mass==0,cp.sum(p)<=Q,
                     cp.SOC(mass,cp.vstack([2*x,2*y,mass-2*p]),axis=0)])
        prob = (1-cos(A))/2+cos(A)*cp.sum(p)+sin(A)*(np.cos(b)@x+(t*np.sin(b))@y)
        sums.append(cp.hstack([cp.sum(p),cp.sum(x),cp.sum(y),t@y,prob]))
    diff = sums[0]-sums[1]
    cons.append(cp.abs(diff[:4])<=np.array([U,V,W,W]))
    problem = cp.Problem(cp.Maximize(diff[4]),cons)
    opts = (dict(eps=1e-9,max_iters=200000) if solver=='SCS' else
            dict(tol_gap_abs=1e-9,tol_gap_rel=1e-9,tol_feas=1e-9))
    problem.solve(solver=solver,**opts)
    if problem.status != cp.OPTIMAL:
        raise RuntimeError(problem.status)
    return dict(value=float(problem.value),violation=max(float(np.max(c.violation())) for c in cons))


def independent_phase():
    """Replace states by tag-conditional averages, leaving the event stream fixed."""
    rows = list(construction())
    for j,t,b,p,r,e in rows:
        avg = sum(2*weight*state for h,s,_,weight,state,_ in rows if h==j and s==t)
        yield j,t,b,p,avg,e


def run():
    a = arc()
    rows = moments(construction())
    other = moments(independent_phase())
    alt = moments(construction(polar=(A,radians(5.84))))
    rng = np.random.default_rng(SEED)
    b = rng.uniform(0,MAX,10000)
    residual = abs(np.exp(1j*b)-a['multiplier']*np.exp(1j*MAX/2))
    radius = hypot(cos(MAX/2)-a['multiplier'],sin(MAX/2))
    return dict(seed=SEED,formula=a,maximum_sampled_residual=float(residual.max()),
                exact_residual=radius,dual_value=U*cos(A)+sin(A)*(
                    a['multiplier']*a['projection']+a['radius']*radius),
                moments=rows.tolist(),attained=float(rows[0,-1]-rows[1,-1]),
                sufficient_radius_deg=degrees((TARGET-a['bound'])/(sin(A)+2*f(Q))),
                independent_phase_gap=float(other[0,-1]-other[1,-1]),
                matching_calibration_error=float(np.max(abs(other[:,:6]-rows[:,:6]))),
                polar_attack=float(alt[0,-1]-alt[1,-1]),
                socp={str(k):{s:optimize(k,s) for s in ('CLARABEL','SCS')}
                      for k in [2,5,17]})


if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))
