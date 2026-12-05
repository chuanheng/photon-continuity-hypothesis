"""Synthetic falsification-control studies, not laboratory measurements."""
import json
import numpy as np
from scipy.optimize import linprog
from scipy.stats import t

SEED = 128291
W = np.array([1., -1., -1., 1.])


def missing_binary():
    observed = np.array([.98,.96,.96,.90])
    rates = np.array([.06,.06,.06,.10])
    lower = observed*rates
    upper = lower+1-observed
    vals = np.array([lower + (upper-lower)*((mask >> np.arange(4))&1) for mask in range(16)]) @ W
    return dict(complete_case=float(rates@W), min=float(vals.min()), max=float(vals.max()),
                missing_mass=float((1-observed).sum()))


def replicated_reset_measurement():
    rng=np.random.default_rng(SEED)
    x=rng.uniform(.1,.9,200000)
    y=.03+.08*x+rng.normal(0,.003,len(x))
    x1=x+rng.normal(0,.2,len(x))
    x2=x+rng.normal(0,.2,len(x))
    cov=lambda a,b: np.cov(a,b,ddof=1)[0,1]
    atten=cov(x1,y)/cov(x1,x1)
    replicate=cov(x1,y)/cov(x1,x2)
    rho=.5
    x2_shared=x+(x1-x)*rho+rng.normal(0,.2*np.sqrt(1-rho**2),len(x))
    shared=cov(x1,y)/cov(x1,x2_shared)
    return dict(n=len(x), naive=float(atten), replicate=float(replicate), with_shared_error=float(shared), truth=.08)


def block_hysteresis_randomization():
    # Each row is a randomized ordering of the four labelled cells.
    rng=np.random.default_rng(SEED+1)
    perm=rng.random((40000,4)).argsort(axis=1)
    temporal=np.array([0.,.01,.02,.04])
    fixed=float(temporal@W)
    y=temporal[perm]@W
    # Worst-case even after randomization: a label-specific carry-over can bias.
    direct_carry=np.array([0.,0.,0.,.012])
    return dict(n=len(perm), fixed=fixed, average_randomized=float(y.mean()),
                average_with_label_carry=float((y+direct_carry@W).mean()))


def block_coverage():
    rng=np.random.default_rng(SEED+2)
    nrep,b,k=16000,12,8
    y=rng.normal(0,.03,(nrep,b,1))+rng.normal(0,.02,(nrep,b,k))
    flat=y.reshape(nrep,-1)
    block=y.mean(axis=2)
    def coverage(a):
        n=a.shape[1]
        hw=t.ppf(.975,n-1)*a.std(axis=1,ddof=1)/np.sqrt(n)
        return float(np.mean(abs(a.mean(axis=1))<=hw))
    return dict(nrep=nrep,blocks=b,repeats_per_block=k,coverage_naive=coverage(flat),coverage_blocks=coverage(block))


def calibrated_gate_bounds():
    # Poisson rival on each off-time stratum; counts are synthetic means.
    # Response is normalized so one unit of true rate gives eta units read back.
    reading=np.array([.015,.021,.035])
    eta_lo=np.array([.65,.70,.72])
    eta_hi=np.array([.80,.84,.90])
    bg_lo=np.array([.003,.004,.006])
    bg_hi=np.array([.007,.008,.013])
    lo=np.maximum(0,(reading-bg_hi)/eta_hi)
    hi=(reading-bg_lo)/eta_lo
    w=np.array([.2,.5,.3])
    return dict(lo=lo.tolist(),hi=hi.tolist(),combined=[float(w@lo),float(w@hi)],
                point_plugin=float(w@((reading-.005)/.8)))


def blind_instrument_migration():
    # Standard common timing jitter plus instrument-specific gate jitter.
    # The overlap is reduced by relative delay; populations are not changed.
    width=np.array([.45,1.1])
    src=np.array([.22,.25])
    target=np.array([.38,.50])
    curve=lambda sigma: 1/np.sqrt(1+2*width**2*(.38**2+sigma**2))
    pred=curve(src)
    actual=curve(target)
    return dict(src=pred.tolist(), target=actual.tolist(),
                max_migration_bias=float(np.max(abs(actual-pred))))


def control_rank_after_stratification():
    # An extra detector readout breaks equality of two ordinary columns
    # only under a pre-measured nonzero selector coefficient.
    A=np.array([[1.,1.],[.4,.4],[.35,.35]])
    beta=np.array([.021,.05])
    augmented=np.r_[A,[[.7,-.15]]]
    unobserved_variant=np.r_[A,[[.7,.7]]]
    return dict(baseline_rank=int(np.linalg.matrix_rank(A)),
                aux_rank=int(np.linalg.matrix_rank(augmented)),
                uncontrolled_aux_rank=int(np.linalg.matrix_rank(unobserved_variant)),
                identical_baseline_residual=float(np.max(abs(A@beta-A@beta[::-1]))),
                swap_aux_mismatch=float(abs((augmented@beta-augmented@beta[::-1])[-1])))


def convex_instrument_envelope():
    # Same ordinary mechanisms shared across the held-out devices, distinct
    # mixtures permitted only as specified by independently declared constraints.
    A=np.array([[.8,.3,.2],[.2,.7,.4],[.4,.3,.8]])
    y=np.array([.032,.039,.041])
    out=[]
    for thirdmax in (.012,.06):
        # Auxiliary e: minimize L-infinity prediction residual over box.
        E=np.ones((3,1))
        sol=linprog([0,0,0,1], A_ub=np.r_[np.c_[A,-E],np.c_[-A,-E]],
                    b_ub=np.r_[y,-y],bounds=[(0,.06),(0,.06),(0,thirdmax),(0,None)],method='highs')
        if not sol.success: raise ValueError(sol.message)
        out.append(dict(thirdmax=thirdmax,residual=float(sol.fun),witness=sol.x[:3].tolist()))
    return dict(cases=out)


def effective_independent_blocks():
    # A complete log of attempted gates allows bounds on independent cluster sizes.
    n = np.array([24,6,12,60,10,8],dtype=float)
    cluster_w = n/n.sum()
    eff = 1/(cluster_w@cluster_w)
    return dict(total_gates=int(n.sum()), full_cluster_n=len(n), perfectly_correlated_eff=float(eff),
                variance_ratio=float(n.sum()/eff),max_cluster_weight=float(cluster_w.max()))


def two_stage_error_allocation():
    # One-sided held-out test on a Gaussian contrast plus independently valid
    # calibration coverage. Mixture illustrates unconditional false alarms.
    rng=np.random.default_rng(SEED+3)
    n=200000
    bad=rng.random(n)<.02
    noise=rng.standard_normal(n)
    from scipy.stats import norm
    observed=noise+4.*bad
    wrong=float(np.mean(observed>norm.ppf(.95)))
    allocated=float(np.mean(observed>norm.ppf(.97)))
    return dict(n=n, calibration_failure_rate=float(bad.mean()), wrong_type1=wrong,
                corrected_type1=allocated, union_bound=.05)


def run():
    models=(missing_binary,replicated_reset_measurement,block_hysteresis_randomization,
            block_coverage,calibrated_gate_bounds,blind_instrument_migration,
            control_rank_after_stratification,convex_instrument_envelope,
            effective_independent_blocks,two_stage_error_allocation)
    return {f.__name__:f() for f in models}

if __name__ == '__main__':
    print(json.dumps(run(), indent=2))
