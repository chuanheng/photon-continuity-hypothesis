"""v13.06–v13.11: conditional bounds and synthetic validation."""
import numpy as np
from scipy.optimize import linprog
from scipy.stats import norm

SEED=130611


def complex_error_disk():
    a=.82*np.exp(.19j); radius=.07
    leakage=.05-.04j; eps_p=.002; eps_m=.003
    circle=np.exp(1j*np.linspace(0,2*np.pi,721))
    errors=-radius*circle*leakage
    max_grid=np.max(np.abs(errors))/abs(1+a)
    bound=(radius*abs(leakage)+abs(a)*eps_p+eps_m)/abs(1+a)
    # Align the error vectors to attain the triangle bound.
    phase=errors[27]/abs(errors[27])
    exact=abs((errors[27]+phase*(abs(a)*eps_p+eps_m))/(1+a))
    return dict(gain_only=float(max_grid),all_errors=float(bound),attained=float(exact))


def saturation_calibration_box():
    # Reference r=A*tanh(g*x/A). For fixed x>=0, r increases in A and g.
    observed=.009; a_nom=.011; g_nom=.9
    def upper(a_low,g_low,noise):
        e=observed+noise
        return None if e>=a_low else float(a_low/g_low*np.arctanh(e/a_low))
    return dict(nominal=upper(a_nom,g_nom,0.), finite_box=upper(.0105,.8,.0005),
                no_finite_bound=upper(.0094,.8,.0005))


def repeated_looks():
    rng=np.random.default_rng(SEED)
    n,k,rho=100000,5,.5
    x=rng.normal(size=(n,k))
    for j in range(1,k): x[:,j]=rho*x[:,j-1]+np.sqrt(1-rho*rho)*x[:,j]
    m=np.max(abs(x),axis=1)
    return dict(paths=n,looks=k,rho=rho,single=float(np.mean(abs(x[:,0])>norm.isf(.025))),
                naive=float(np.mean(m>norm.isf(.025))),
                bonferroni=float(np.mean(m>norm.isf(.05/(2*k)))))


def stratified_ranks():
    # A low-noise cohort with 39 calibration vectors; a distinct high-noise
    # deployment cohort with an equally sized separate calibration stream.
    rng=np.random.default_rng(SEED+1)
    n=40000
    narrow=np.max(abs(rng.standard_normal((n,39))),axis=1)
    wide=1.7*np.max(abs(rng.standard_normal((n,39))),axis=1)
    new=1.7*abs(rng.standard_normal(n))
    return dict(replications=n,ncal=39,wrong_stratum=float(np.mean(new<=narrow)),
                matched_high_noise=float(np.mean(new<=wide)),matched_rank=39/40)


def shared_reference_bias():
    # Two references observe both sign directions, with a common additive bias.
    c=np.array([[1.,1.,1.],[1.,-1.,1.]])
    main=np.array([1.,-.6,0.])
    def bound(bias):
        s=linprog(-main,A_ub=np.r_[c,-c],b_ub=np.full(4,.005),
                  bounds=[(-.03,.03),(-.03,.03),(-bias,bias)],method='highs')
        assert s.success
        return dict(max_drift=float(-s.fun),witness=s.x.tolist(),readouts=(c@s.x).tolist())
    return dict(zero=bound(0.),correlated_bias=bound(.015))


def nonlinear_reference_fold():
    x=.025
    # A control with reversed sensitivity outside its calibrated neighborhood.
    quad=lambda v: v-40*v*v
    mirror=lambda v: v+40*v*v
    return dict(control_at_zero=quad(0.),control_at_drift=quad(x),
                second_at_drift=mirror(x),uncovered_main=x,
                recovered_from_pair=(quad(x)+mirror(x))/2)
