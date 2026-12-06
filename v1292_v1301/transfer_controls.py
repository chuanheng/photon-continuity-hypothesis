"""v12.96–v13.01: ordinary-mechanism counterexamples (synthetic)."""
import numpy as np
from scipy.optimize import linprog
SEED=129601


def blind_direction():
    x=np.array([.025,-.025])
    c=np.array([[1.,1.]])
    m=np.array([1.,-.6])
    def solve(a):
        sol=linprog(-m,A_ub=np.r_[a,-a],b_ub=np.full(2*len(a),.005),
                    bounds=[(-.03,.03)]*2,method='highs')
        assert sol.success
        return float(-sol.fun)
    second=np.r_[c,[[1.,-1.]]]
    return dict(control=float((c@x)[0]),main=float(m@x),
                bound_one=solve(c),bound_two=solve(second))


def bidirectional_injection():
    # Local odd slope plus a physically ordinary even curvature.
    h=.02
    response=lambda x: .4*x+6*x*x
    base=response(0.)
    one=(response(h)-base)/h
    both=(response(h)-response(-h))/(2*h)
    even=(response(h)+response(-h)-2*base)/(2*h*h)
    # A cubic violates the interpretation of the symmetric finite difference as a derivative.
    curved=lambda x:response(x)+110*x**3
    return dict(one_sided=one,symmetric=both,even_curvature=even,
                cubic_bias=(curved(h)-curved(-h))/(2*h)-both)


def reset_transfer_joint():
    # Independent bounded controls can tightly constrain a shared drift only
    # if their calibration offsets share the declared sign and magnitude.
    y=np.array([.035,-.031])
    a=np.array([[1.,1.],[1.,-1.]])
    e=.004
    def bound(M, bounds):
        loss=np.array([1.,0.]+([0.] if len(bounds)==3 else []))
        kwargs=dict(A_ub=np.r_[M,-M],b_ub=np.r_[y+e,-y+e],bounds=bounds,method='highs')
        lo=linprog(loss,**kwargs);hi=linprog(-loss,**kwargs)
        assert lo.success and hi.success
        return [float(lo.fun),float(-hi.fun)]
    joint=bound(a,[(-.1,.1),(-.05,.05)])
    separate=bound(np.array([[1.,1.,0.],[1.,0.,-1.]]),[(-.1,.1),(-.05,.05),(-.05,.05)])
    return dict(shared=joint,separate=separate)


def spectral_tail_migration():
    # Equal second moment; different characteristic weighting by the optical mode.
    w=np.array([.5,1.5])
    sigma=.6
    tail=.1
    gaussian=1/np.sqrt(1+2*w*w*sigma*sigma)
    discrete=1-tail+tail*np.exp(-w*w*sigma*sigma/tail)
    return dict(variance=sigma*sigma,gaussian=gaussian.tolist(),tail_case=discrete.tolist(),
                max_gap=float(max(abs(gaussian-discrete))))


def cumulative_deadtime_holdout():
    # Standard nonparalyzable detector response with a common incident flux
    # during calibration, and a different flux in the predeclared holdout.
    deadtime=np.array([.02,.12])
    cal=2.;hold=8.
    rate=lambda f: f/(1+deadtime*f)
    ratio_cal=rate(cal)[1]/rate(cal)[0]
    target=rate(hold)
    predicted=ratio_cal*target[0]
    corrected_ratio=(target[1]/(1-deadtime[1]*target[1]))/(target[0]/(1-deadtime[0]*target[0]))
    return dict(calibration_ratio=float(ratio_cal),holdout_ratio=float(target[1]/target[0]),
                relative_error=float((predicted-target[1])/target[1]),
                corrected_flux_ratio=float(corrected_ratio))


def supplementary_holdout():
    # Curvature forced by a standard third nuisance; one chosen extra
    # setting exposes that two-column calibration had zero residual.
    a=np.array([[1.,0.,0.],[1.,1.,0.],[1.,2.,1.],[1.,3.,3.]])
    b=np.array([.02,.01,.008])
    y=a@b
    predicted=a[:, :2]@np.linalg.solve(a[:2,:2],y[:2])
    identified=np.linalg.solve(a[:3,:], y[:3])
    return dict(calibration_residual=float(max(abs(y[:2]-predicted[:2]))),
                extended_residual=float(max(abs(y-predicted))),
                blind_residual_after_third=float(abs((a@identified-y)[-1])))
