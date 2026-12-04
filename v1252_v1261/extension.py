"""Synthetic transfer and joint calibration audits for v12.55–v12.61."""
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.stats import binom

SEED = 125263


def lifetime_transfer():
    # Calibration and signal populate two ordinary material modes differently.
    times = np.arange(9)
    modes = np.exp(-times[:, None] / np.array([1.2, 5.0]))
    calibration = modes @ [.85, .15]
    signal = modes @ [.25, .75]
    fit = np.linalg.lstsq(modes[:2], signal[:2], rcond=None)[0]
    return dict(delay=4, transferred=float(calibration[4]), observed=float(signal[4]),
                early_fit_weights=fit.tolist(), holdout_error=float(max(abs(modes[2:] @ fit - signal[2:]))))


def empty_gate_afterpulse():
    rng = np.random.default_rng(SEED)
    delays = np.arange(1, 9)
    quiet = .002
    triggered = quiet + (1-quiet)*.08*np.exp(-delays/2)
    gates = 30000
    observed = rng.binomial(gates, triggered)/gates
    # Same two gates can produce different click correlations despite zero illumination.
    return dict(gates_per_delay=gates, rates=observed.tolist(), theory=triggered.tolist(),
                max_error=float(max(abs(observed-triggered))), quiet=quiet)


def spectral_crosstalk():
    flips = np.array([.01, .13])
    reference = np.array([.9, .1]) @ flips
    signal = np.array([.2, .8]) @ flips
    probability = .72
    observed = signal+(1-2*signal)*probability
    return dict(reference_flip=float(reference), signal_flip=float(signal),
                inferred_with_reference=float((observed-reference)/(1-2*reference)),
                inferred_matched=float((observed-signal)/(1-2*signal)), true=probability)


def coherent_control_budget():
    # Three aligned ordinary field contributions with independent amplitude bounds.
    bounds = np.array([.02, .03, .04])
    theta = np.linspace(0, 2*np.pi, 81)
    fields = bounds[0]+bounds[1]*np.exp(1j*theta[:,None])+bounds[2]*np.exp(1j*theta[None,:])
    return dict(worst_intensity=float(abs(fields).max()**2), incoherent_sum=float(bounds@bounds),
                triangle_error=float(abs(abs(fields).max()-bounds.sum())))


def composite_count_likelihood():
    trials, observed = 40, 8
    prediction = lambda p: binom.sf(observed-1, trials, p)
    lo, hi = .07, .16
    # Likelihood-ratio MLE under the constrained ordinary event-rate interval.
    fit = minimize_scalar(lambda p: -binom.logpmf(observed,trials,p),bounds=(lo,hi),method="bounded")
    lr = 2*(binom.logpmf(observed,trials,observed/trials)-binom.logpmf(observed,trials,hi))
    return dict(trials=trials, observed=observed, nominal_tail=float(prediction(lo)),
                worst_tail=float(prediction(hi)), fitted_null=float(fit.x),
                analytic_null=hi, likelihood_ratio=float(lr))


def chronological_holdout():
    # A common detector rate drifts between two four-block cohorts.
    values = .017 + .006*np.arange(8)
    train, heldout = values[:4], values[4:]
    fixed = train.mean()
    linear = np.polyval(np.polyfit(np.arange(4),train,1),np.arange(4,8))
    return dict(fixed_rmse=float(np.sqrt(np.mean((heldout-fixed)**2))),
                linear_error=float(max(abs(linear-heldout))), heldout=heldout.tolist())


def blind_phase_scan():
    rng = np.random.default_rng(SEED+1)
    repeats, candidates = 24000, 12
    discovery = rng.normal(size=(repeats,candidates))
    independent = rng.normal(size=(repeats,candidates))
    selected = discovery.argmax(axis=1)
    winner = discovery[np.arange(repeats),selected]
    heldout = independent[np.arange(repeats),selected]
    threshold = 1.6448536269514722
    return dict(repeats=repeats, candidates=candidates, reused_rate=float(np.mean(winner>threshold)),
                frozen_rate=float(np.mean(heldout>threshold)), reused_exact=1-.95**candidates)


def run_extension():
    return {model.__name__:model() for model in (lifetime_transfer, empty_gate_afterpulse, spectral_crosstalk,
            coherent_control_budget, composite_count_likelihood, chronological_holdout, blind_phase_scan)}
