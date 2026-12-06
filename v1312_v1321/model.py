"""v13.12–v13.15: synthetic optical and instrumental counterexamples."""
import json
import numpy as np
from . import calibration as q

SEED=131215


def pilot_bandwidth_mismatch():
    # Common group delay already removed by a narrow pilot; residual quadratic
    # spectral phase is invisible at the center and relevant to signal overlap.
    beta=.85
    widths=np.array([.22,1.05])
    grid=np.linspace(-8,8,30001)
    measured=[]
    for s in widths:
        weight=np.exp(-grid*grid/(2*s*s))
        overlap=(weight*np.exp(1j*beta*grid*grid)).sum()/weight.sum()
        measured.append(float(abs(overlap)**2))
    theory=1/np.sqrt(1+4*beta*beta*widths**4)
    return dict(pilot_signal=measured,theory=theory.tolist(),gap=float(measured[0]-measured[1]))


def herald_audit():
    # Two ordinary strata. The long- and short-arm settings have identical
    # marginal heralding, while the accepted stratum weights differ.
    state=np.array([.55,.45])
    rates=np.array([.11,.015])
    h1=np.array([.60,.20])
    # Reverse the enrichment without changing the overall herald rate.
    h2=np.array([.32,float((state@h1-state[0]*.32)/state[1])])
    def compute(h):
        p=float(state@h)
        selected=float((state*h)@rates/p)
        reconstructed=float(np.sum(state*h*rates/h))
        return [p,selected,reconstructed]
    a,b=compute(h1),compute(h2)
    wrong_b=float(np.sum(state*h2*rates/h1))
    return dict(case_a=a,case_b=b,postselected_gap=a[1]-b[1],
                transported_propensity_gap=a[2]-wrong_b,
                unconditional_gap=a[2]-b[2],full_support_min=float(min(h1.min(),h2.min())))


def allocate_noise_budget():
    # Independent sample means for signal and the measured drift reference.
    n=120
    sigma_main=.025; sigma_ref=.07; transfer=1.3
    g=np.arange(1,n)
    var=sigma_main**2/g+(transfer*sigma_ref)**2/(n-g)
    i=int(np.argmin(var))
    continuous=n*sigma_main/(sigma_main+transfer*sigma_ref)
    return dict(main_opt=int(g[i]), reference_opt=int(n-g[i]),
                equal_se=float(np.sqrt(var[n//2-1])),optimal_se=float(np.sqrt(var[i])),
                continuous_main=float(continuous))


def randomized_reset_order():
    # Column-stochastic maps for a hidden two-level ordinary device state.
    # These classical channels are realizable as measure-and-prepare maps.
    A=np.array([[1.,.8],[0.,.2]])
    B=np.array([[.4,.05],[.6,.95]])
    p=np.array([.8,.2])
    order_ab=float((B@A@p)[1])
    order_ba=float((A@B@p)[1])
    rng=np.random.default_rng(SEED)
    # Random assignment and condition on order; ordinary order effect survives.
    design=rng.integers(0,2,50000)
    p_active=np.where(design==0,order_ab,order_ba)
    click=rng.random(len(design))<p_active
    return dict(ab=order_ab,ba=order_ba,analytic_gap=order_ab-order_ba,
                randomized_gap=float(click[design==0].mean()-click[design==1].mean()),
                column_sums=np.r_[A.sum(axis=0), B.sum(axis=0)].tolist())


def run():
    return {f.__name__:f() for f in (pilot_bandwidth_mismatch,herald_audit,
                                     allocate_noise_budget,randomized_reset_order,q.spectral_support_bound,
        q.finite_grid_alias,q.selection_interval,q.paired_reference_variance,q.relaxed_order,q.joint_residual_profile)}


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
