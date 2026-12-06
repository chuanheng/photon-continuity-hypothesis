"""v13.02–v13.05: synthetic limits of transfer certificates."""
import json
import numpy as np
from . import uncertainty as u

SEED = 130205


def rank_with_calibration_error():
    # True C is within operator-norm radius e of nominal C0.
    e=.06
    reference_norm=.008
    drift_norm=.08
    main=np.array([0.,1.])
    rows=[]
    for s in (.05,.25):
        c=np.diag([1.,s])
        lower=max(0,s-e)
        # Exact worst case for these diagonal examples: minimum perturbed
        # sensitivity is along the second coordinate and saturates Weyl.
        b=drift_norm if lower==0 else min(drift_norm,reference_norm/lower)
        x=np.array([0.,b])
        delta=np.diag([0.,-min(e,s)])
        rows.append(dict(nominal_smin=s,robust_smin=lower,
                         main_bound=b,observed_norm=float(np.linalg.norm((c+delta)@x)),
                         witness_effect=float(main@x)))
    return dict(cases=rows, transfer_radius=e)


def antisymmetric_phase():
    # A calibrated phase reversal flips the ordinary offset, not the main response.
    signal=.03+.02j
    offset=.05-.04j
    eps=.12
    angle=.18
    observed_plus=signal+offset
    observed_minus=signal-(1-eps)*np.exp(1j*angle)*offset
    naive=(observed_plus+observed_minus)/2
    a=(1-eps)*np.exp(1j*angle)
    corrected=(a*observed_plus+observed_minus)/(1+a)
    return dict(uncalibrated_bias=float(abs(naive-signal)),
                calibrated_bias=float(abs(corrected-signal)),
                amplitude_only_bias=float(abs(((1-eps)*observed_plus+observed_minus)/(2-eps)-signal)))


def saturated_reference():
    # Odd smooth ordinary reference response; main remains linear.
    x=.045
    amp=.010
    measurement_ceil=.0099
    residual=amp*np.tanh(x/amp)
    inferred=amp*np.arctanh(measurement_ceil/amp)
    # Under a ceiling >= saturation, a finite amplitude bound from reference alone is impossible.
    return dict(main=x, nonlinear_reference=float(residual),
                naive_linear_upper=measurement_ceil,
                inverse_upper=float(inferred),
                crossing=bool(abs(residual)>measurement_ceil),
                larger_ceiling=.0105)


def simultaneous_rank_score():
    rng=np.random.default_rng(SEED)
    reps, n, instruments = 30000,19,3
    calib=abs(rng.standard_normal((reps,n,instruments)))
    stable=abs(rng.standard_normal((reps,instruments)))
    shifted=stable.copy()
    shifted[:,-1]*=1.55
    # With 19 calibration scores, max yields rank coverage 19/20.
    joint=calib.max(axis=(1,2))
    point=calib.max(axis=1)
    return dict(replications=reps, calibration=n,
                joint=float(np.mean(stable.max(axis=1)<=joint)),
                separate=float(np.mean((stable<=point).all(axis=1))),
                separate_theory=(19/20)**3,
                shifted=float(np.mean(shifted.max(axis=1)<=joint)),
                shifted_scale=1.55)


def run():
    return {f.__name__:f() for f in (rank_with_calibration_error,antisymmetric_phase,
                                     saturated_reference,simultaneous_rank_score,
        u.complex_error_disk,u.saturation_calibration_box,u.repeated_looks,u.stratified_ranks,
        u.shared_reference_bias,u.nonlinear_reference_fold)}


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
