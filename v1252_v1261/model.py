"""Partial checkpoint: independently calibrated optical and detector limits."""
import json
import numpy as np
from scipy.optimize import curve_fit
from .extension import run_extension

SEED = 125261


def bypass_bound():
    trials, confidence, minimum_efficiency = 4000, .95, .8
    # Exact one-sided bound with zero monitor detections and known efficiency floor.
    click_limit = -np.expm1(np.log1p(-confidence)/trials)
    leakage = click_limit/minimum_efficiency
    main_probability = .40
    cross_limit = 2*np.sqrt(leakage*main_probability)
    amplitude = np.sqrt(leakage)
    settings = np.linspace(-np.pi, np.pi, 1001)
    fringes = abs(np.sqrt(main_probability)+amplitude*np.exp(1j*settings))**2
    return dict(trials=trials, leakage_limit=float(leakage), cross_limit=float(cross_limit),
                signal_shift_limit=float(leakage+cross_limit),
                direct_phase_scan_error=float(abs(fringes.max()-main_probability-leakage-cross_limit)))


def common_phase_reference():
    rng = np.random.default_rng(SEED)
    count = 4096
    common_drift = rng.uniform(-np.pi,np.pi,count)
    signal_jitter = rng.normal(scale=.1,size=count)
    reference_jitter = rng.normal(scale=.15,size=count)
    theta = .32
    signal = .8*np.exp(1j*(theta+common_drift+signal_jitter))
    reference = np.exp(1j*(common_drift+reference_jitter))
    corrected = np.mean(signal*reference.conj())
    mismatched = np.mean(signal*np.roll(reference,1).conj())
    return dict(blocks=count, corrected_phase=float(np.angle(corrected)),
                corrected_visibility=float(abs(corrected)), stale_visibility=float(abs(mismatched)),
                expected_visibility=float(.8*np.exp(-(.1**2+.15**2)/2)))


def detector_recovery():
    rng = np.random.default_rng(SEED+1)
    slots = np.array([1., 2., 3., 4., 6., 9., 14.])
    count = 20000
    efficiency, dead_offset, tau = .6, 1., 2.
    def probability(delay, recovery):
        return efficiency*(1-np.exp(-np.maximum(0.,delay-dead_offset)/recovery))
    rates = rng.binomial(count, probability(slots,tau))/count
    fitted = curve_fit(probability,slots,rates,p0=[3.],bounds=(.05,20.))[0][0]
    residual = abs(probability(slots,fitted)-rates)
    step_residual = abs(np.where(slots>dead_offset,efficiency,0.)-rates)
    return dict(gates_per_delay=count, delay_count=len(slots), tau_fit=float(fitted),
                max_profile_residual=float(max(residual)), max_step_residual=float(max(step_residual)))


def run():
    baseline = {model.__name__: model() for model in (bypass_bound, common_phase_reference, detector_recovery)}
    return {**baseline, **run_extension()}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
