"""Operational optical-memory controls. All inputs are synthetic."""
import json
import numpy as np

SEED = 124251


def coherent_loss_return():
    eta, thermal = .64, .25
    cosine, sine = np.sqrt(eta), np.sqrt(1-eta)
    first = np.array([[cosine, -sine], [sine, cosine]])
    same_port = first.T @ first
    # Refresh: row 0 is the first-stage output, row 2 is a fresh thermal port.
    first_with_fresh = np.eye(3)
    first_with_fresh[:2, :2] = first
    new_port = np.array([cosine, 0., sine]) @ first_with_fresh
    return dict(return_amplitude=float(same_port[0, 0]), fresh_amplitude=float(new_port[0]),
                fresh_added_thermal=float(thermal*sum(new_port[1:]**2)))


def detector_dead_time():
    rng = np.random.default_rng(SEED)
    trials, probability = 160000, .23
    arrivals = rng.random(trials) < probability
    clicks = np.zeros(trials, bool)
    for index, event in enumerate(arrivals):
        clicks[index] = event and (index == 0 or not clicks[index-1])
    return dict(trials=trials, stationary=float(clicks.mean()), exact=probability/(1+probability),
                next_given_click=float(clicks[1:][clicks[:-1]].mean()),
                next_given_quiet=float(clicks[1:][~clicks[:-1]].mean()))


def entanglement_witness():
    bell = np.array([1., 0., 0., 1.])/np.sqrt(2)
    pure = np.outer(bell, bell)
    results = []
    for visibility in (.30, .36, .80):
        state = visibility*pure + (1-visibility)*np.eye(4)/4
        transpose = state.reshape(2, 2, 2, 2).transpose(0, 3, 2, 1).reshape(4,4)
        results.append([visibility, float(bell@state@bell), float(np.linalg.eigvalsh(transpose)[0])])
    return dict(rows=results, separable_fidelity_bound=.5)


def imperfect_reset():
    p = .15
    rho = np.array([[.5, 0, 0, .5], [0,0,0,0], [0,0,0,0], [.5,0,0,.5]])
    cnot = np.eye(4)[[0, 1, 3, 2]]
    readout = np.kron([[0,1],[1,0]], np.eye(2))
    replaced = np.diag([.5, 0., .5, 0.])
    def contrast(state):
        return float(np.trace(readout @ cnot @ state @ cnot))
    return dict(reset_failure=p, recovered_x=contrast(p*rho + (1-p)*replaced),
                coherent_leakage=contrast(.05*rho+.95*replaced))


def non_gaussian_phase():
    sigma = .8
    harmonic = np.arange(1, 5)
    # Both laws have mean zero and variance sigma squared.
    gaussian = np.exp(-.5*(harmonic*sigma)**2)
    binary = np.cos(harmonic*sigma)
    return dict(variance=sigma**2, gaussian=gaussian.tolist(), binary=binary.tolist())


def order_carryover():
    # A block has the same current-setting balance in both schedules.
    def estimates(settings):
        previous = np.roll(settings, 1)
        response = .22*settings + .14*previous
        matrix = np.column_stack([settings, previous])
        fitted = np.linalg.lstsq(matrix, response, rcond=None)[0]
        return [int(np.linalg.matrix_rank(matrix)), float(settings@response/(settings@settings)), fitted.tolist()]
    alternating = np.tile([1., -1.], 16)
    balanced_lags = np.tile([1., 1., -1., -1.], 8)
    return dict(alternating=estimates(alternating), balanced_lags=estimates(balanced_lags))


def drift_reference_budget():
    rng = np.random.default_rng(SEED+1)
    count = 20000
    drift = rng.normal(scale=.10, size=count)
    signal = .04 + drift + rng.normal(scale=.03, size=count)
    matching = drift + rng.normal(scale=.02, size=count)
    stale = rng.normal(scale=np.sqrt(.10**2+.02**2), size=count)
    return dict(draws=count, same_block_rms=float(np.sqrt(np.mean((signal-matching-.04)**2))),
                stale_rms=float(np.sqrt(np.mean((signal-stale-.04)**2))))


def finite_local_oscillator():
    rng = np.random.default_rng(SEED+2)
    signal, oscillator = 2., 3.
    plus, minus = (oscillator+signal)**2/2, (oscillator-signal)**2/2
    count = 80000
    difference = (rng.poisson(plus,count)-rng.poisson(minus,count))/oscillator
    return dict(draws=count, quadrature_mean=float(difference.mean()),
                quadrature_variance=float(difference.var()), exact_variance=1+(signal/oscillator)**2)


def saturation_g2():
    from scipy.stats import poisson

    number = np.arange(60)
    weights = poisson.pmf(number, 1.5)
    eta = .65
    mu = 1.5*eta
    photon_mean = mu
    first = [float(np.sum(weights*(1-(1-e/2)**number))) for e in (eta, .1)]
    pair = [float(np.sum(weights*(1-2*(1-e/2)**number+(1-e)**number))) for e in (eta, .1)]
    # Use the correct click normalization and separately show a biased count normalization.
    return dict(incident_g2=float(np.sum(weights*number*(number-1))/np.sum(weights*number)**2),
                click_g2=[b/a**2 for a,b in zip(first,pair)], saturated_count_proxy=4*pair[0]/photon_mean**2)


def heldout_decay():
    lags = np.arange(6)
    ordinary = .6*.85**lags + .4*.25**lags
    single = ordinary[1]**lags
    # A positive two-mode law obeys m2 - m1^2 = Var(lambda).
    hankel = ordinary[2]-ordinary[1]**2
    return dict(lags=lags.tolist(), one_mode_error=float(np.max(abs(ordinary[2:]-single[2:]))),
                two_mode_hankel=float(hankel), lag2_variance_formula=.6*.4*(.85-.25)**2)


def run():
    return {model.__name__: model() for model in (
        coherent_loss_return, detector_dead_time, entanglement_witness,
        imperfect_reset, non_gaussian_phase, order_carryover, drift_reference_budget,
        finite_local_oscillator, saturation_g2, heldout_decay,
    )}


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
