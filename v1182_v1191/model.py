"""Reachable phase references, unit-efficiency two-photon trials."""
import json
import numpy as np
from scipy.stats import betabinom, binom
from v1172_v1181.model import count_probabilities


def run():
    angle=.33
    ref=np.array([.5,1/np.sqrt(2),.5])
    direct,mirror=[count_probabilities(ref,angle,p)[0] for p in (0,np.pi)]
    grid=2*np.pi*np.arange(32)/32
    relative=[count_probabilities(ref*np.exp(1j*p*np.arange(3)),angle,0)[0] for p in grid]
    common=[count_probabilities(ref*np.exp(2j*p),angle,0)[0] for p in grid]
    # Orthogonal input supermodes + and - with spectral overlap v.
    q=(1+np.sin(2*angle))/2
    overlap=.7
    paired=(1+overlap**2)*q*(1-q)
    n=24
    # Bounded additive calibration errors, independently verified only in a real experiment.
    low=min(1.,mirror+.05)
    high=max(0.,direct-.05)
    k=next(k for k in range(n+2) if binom.sf(k-1,n,low)<=.01)
    concentration = 8.
    correlated_tail = betabinom.sf(k-1,n,low*concentration,(1-low)*concentration)

    # Reference and signal have different central wavelengths in a dispersive analyzer.
    dispersion = .5
    reference_offset, signal_offset = -.4, .6
    reference_phase = dispersion*reference_offset
    signal_phase = dispersion*signal_offset
    reference_prediction = count_probabilities(ref,angle,reference_phase)[0]
    signal_probability = count_probabilities(ref,angle,signal_phase)[0]

    # Symmetric three-outcome readout crosstalk.
    confusion = np.full((3,3),.03)
    np.fill_diagonal(confusion,.94)
    true_counts = np.array([.44,.50,.06])
    observed_counts = confusion@true_counts
    recovered_counts = np.linalg.solve(confusion,observed_counts)

    # Independent Gaussian material and instrument phase memories.
    sigma_material, sigma_instrument = .25, .18
    reset_visibilities = np.exp(-.5*np.array([
        sigma_material**2+sigma_instrument**2,
        sigma_instrument**2,
        sigma_material**2,
        0.]))
    recovered_sigmas = np.sqrt(-2*np.log(reset_visibilities[[2,1]]))

    # A curvature bound converts two calibration anchors into an interpolation envelope.
    curvature_bound, anchor_spacing = .16, 1.
    interpolation_bound = curvature_bound*anchor_spacing**2/8
    candidate_gap = .10

    train = np.linspace(-1,1,6)
    holdout = np.array([-.8,-.15,.35,.9])
    candidate = np.sin(1.3*np.r_[train,holdout])
    train_polynomial = np.polyfit(train,candidate[:len(train)],5)
    train_holdout_error = np.max(abs(np.polyval(train_polynomial,holdout)-candidate[len(train):]))
    expanded_polynomial = np.polyfit(np.r_[train,holdout],candidate,9)
    expanded_error = np.max(abs(np.polyval(expanded_polynomial,np.r_[train,holdout])-candidate))
    return {'reachable':[float(direct),float(mirror)],
            'twirls':[float(np.mean(relative)),float(np.mean(common))],
            'orthogonal_ports':[float(paired),float((1+overlap**2)*(1-q)*q)],
            'count_test':{'n':n,'threshold':k,'worst_false_positive':float(binom.sf(k-1,n,low)),
                          'minimum_power':float(binom.sf(k-1,n,high))},
            'correlated_drift':{'concentration':concentration,'tail_probability':float(correlated_tail)},
            'spectral_transfer':{'phase_gap':float(signal_phase-reference_phase),
                                 'probability_bias':float(signal_probability-reference_prediction)},
            'crosstalk':{'condition_number':float(np.linalg.cond(confusion)),
                         'recovery_error':float(np.max(abs(recovered_counts-true_counts)))},
            'factorial_reset':{'visibilities':reset_visibilities.tolist(),
                               'recovered_sigmas':recovered_sigmas.tolist()},
            'coverage':{'interpolation_bound':interpolation_bound,
                        'certified_margin':candidate_gap-interpolation_bound},
            'holdout_family':{'degree5_error':float(train_holdout_error),
                              'expanded_error':float(expanded_error)}}


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
