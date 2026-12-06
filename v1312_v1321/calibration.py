"""v13.16–v13.21 synthetic independent-reference audits."""
import numpy as np
from scipy.optimize import linprog

SEED=131621


def spectral_support_bound():
    # Phase measured up to delta on a known fraction q of optical mass.
    q=.90
    delta=.20
    amplitude=max(0.,q*np.cos(delta)-(1-q))
    phasors=q/2*np.exp(1j*delta)+q/2*np.exp(-1j*delta)+(1-q)*np.exp(1j*np.pi)
    return dict(calibrated_mass=q,phase_envelope=delta,
                lower_overlap2=float(amplitude**2),attained_overlap2=float(abs(phasors)**2),
                full_band_bound_overlap2=float(np.cos(delta)**2))


def finite_grid_alias():
    x=np.linspace(0.,3.,6001)
    phi=.90*np.sin(np.pi*x)**2
    knots=np.arange(4.)
    # Error envelope at any x from a nearest node using a known gradient bound.
    L=.90*np.pi
    raw=np.mean(np.exp(1j*phi[:-1]))
    mids=.90*np.sin(np.pi*(knots[:-1]+.5))**2
    grid_bound=L*.5
    return dict(knot_error=float(np.max(.90*np.sin(np.pi*knots)**2)),
                midpoint_peak=float(mids.max()),nearest_node_bound=float(grid_bound),
                overlap2=float(abs(raw)**2))


def selection_interval():
    # For each setting and layer, frozen P(click and selected) and independent
    # envelope for h=P(selected | layer), conditionally ignorable.
    numerator=np.array([[.021,.007],[.015,.011]])
    low=np.array([[.42,.16],[.28,.27]])
    high=np.array([[.53,.26],[.42,.40]])
    lower=np.sum(numerator/high,axis=1)
    upper=np.sum(numerator/low,axis=1)
    weight=np.sum(numerator/((low+high)/2),axis=1)
    return dict(point_gap=float(weight[0]-weight[1]),
                gap_interval=[float(lower[0]-upper[1]),float(upper[0]-lower[1])])


def paired_reference_variance():
    rng=np.random.default_rng(SEED)
    n=150000
    sig=.04
    ref=.03
    z=rng.standard_normal((3,n))
    d=[]
    for rho in (.75,-.75):
        y=sig*z[0]
        x=ref*(rho*z[0]+np.sqrt(1-rho*rho)*z[1])
        d.append(dict(rho=rho,paired_theory=sig**2+ref**2-2*rho*sig*ref,
                      paired_empirical=float(np.var(y-x,ddof=1)),
                      unpaired_empirical=float(np.var(y-ref*z[2],ddof=1))))
    return dict(cases=d, samples=n)


def relaxed_order():
    # Use prior maps as known controls. A symmetric dwell between resets
    # contracts to a fixed thermal state, and does not restore commutativity.
    A=np.array([[1.,.8],[0.,.2]])
    B=np.array([[.4,.05],[.6,.95]])
    p=np.array([.8,.2])
    Q=np.array([[.85,.85],[.15,.15]])
    gap_b=[]; gap_a=[]
    for retained in (1.,.5,0.):
        R=retained*np.eye(2)+(1-retained)*Q
        a=B@R@A@p
        b=A@R@B@p
        gap_b.append(float((a-b)[1]))
        # When dwell is applied after both, the difference should vanish at 0.
        gap_a.append(float((R@(B@A@p-A@B@p))[1]))
    return dict(between=gap_b,after=gap_a)


def joint_residual_profile():
    # Two holdout observations share nuisance u and reference bias b, plus
    # prescribed additional template z with different relative sign.
    E=np.array([[1.,.5,1.],[.3,-1.,-.5]])
    y=np.array([.033,.005])
    tol=.002
    out=[]
    for c, u_max in ((.004,.025),(.018,.025),(.018,.045)):
        kot=dict(A_ub=np.r_[E,-E], b_ub=np.r_[y+tol,-y+tol],
                 bounds=[(0,u_max),(-c,c),(0,.08)],method='highs')
        s=linprog([0,0,1],**kot)
        if s.success:
            out.append(dict(ref_limit=c,time_loss_limit=u_max,min_template=float(s.fun),
                            witness=s.x.tolist(),fit=(E@s.x).tolist()))
        else:
            out.append(dict(ref_limit=c,time_loss_limit=u_max,min_template=None,status=s.status))
    return dict(cases=out,tolerance=tol)
