"""Robust calibration designs under correlated drift. Synthetic data only."""
import json
import numpy as np
from scipy.stats import betabinom, binom, norm

SEED = 119201


def run():
    rng = np.random.default_rng(SEED)

    # Paired settings share every block drift. Unpaired settings use independent blocks.
    experiments, blocks, shots, delta = 4000, 12, 20, .04
    latent = np.clip(rng.normal(.35,.08,(experiments,blocks)),.05,.85)
    plus = rng.binomial(shots,np.clip(latent+delta,0,1))/shots
    minus = rng.binomial(shots,np.clip(latent-delta,0,1))/shots
    paired = np.mean(plus-minus,axis=1)
    latent2 = np.clip(rng.normal(.35,.08,(experiments,blocks)),.05,.85)
    unpaired = np.mean(plus-rng.binomial(shots,np.clip(latent2-delta,0,1))/shots,axis=1)

    # A reference channel provides a control variate for the same drift.
    drift = rng.normal(0,.08,50000)
    signal = .06+drift+rng.normal(0,.03,50000)
    reference = drift+rng.normal(0,.02,50000)
    beta = np.cov(signal,reference,ddof=0)[0,1]/np.var(reference)
    corrected = signal-beta*reference

    n, threshold, p = 24, 7, .08741964255673651
    concentrations = np.array([4.,8.,20.,100.])
    tails = np.array([betabinom.sf(threshold-1,n,p*k,(1-p)*k) for k in concentrations])

    calibration_error, curvature, spacing = .01,.16,1.
    spectral_bound = calibration_error+curvature*spacing**2/8

    # One-parameter symmetric confusion family, calibrated only to an interval.
    truth = np.array([.44,.50,.06])
    def confusion(c):
        matrix=np.full((3,3),c)
        np.fill_diagonal(matrix,1-2*c)
        return matrix
    observed=confusion(.035)@truth
    inferred=np.array([np.linalg.solve(confusion(c),observed) for c in (.02,.04)])

    sigma_m,sigma_i,rho=.25,.18,.55
    visibility=np.exp(-.5*(sigma_m**2+sigma_i**2+2*rho*sigma_m*sigma_i))
    factorized=np.exp(-.5*sigma_m**2)*np.exp(-.5*sigma_i**2)

    # Time-ordered holdout compared with a random split that leaks late drift.
    times=np.arange(20.)
    drift_series=.003*times+.00035*times**2
    ordered_coef=np.polyfit(times[:12],drift_series[:12],1)
    ordered_error=np.max(abs(np.polyval(ordered_coef,times[12:])-drift_series[12:]))
    random_train=np.r_[np.arange(0,20,2),np.arange(1,12,2)]
    random_test=np.array([i for i in range(20) if i not in random_train])
    random_coef=np.polyfit(times[random_train],drift_series[random_train],1)
    random_error=np.max(abs(np.polyval(random_coef,times[random_test])-drift_series[random_test]))

    shared = .05+drift[:1000]
    signal_shared = .02+shared
    residual_shared = signal_shared-shared-.02
    independent_reference=.05+rng.normal(0,.08,1000)
    residual_independent=signal_shared-independent_reference-.02

    # Fixed-horizon z test versus optional stopping at any interim look.
    sequences=rng.normal(size=(30000,100))
    z=sequences.cumsum(1)/np.sqrt(np.arange(1,101))
    fixed=np.mean(abs(z[:,-1])>norm.ppf(.975))
    optional=np.mean(np.any(abs(z[:,9:])>norm.ppf(.975),axis=1))

    settings=np.linspace(0,1,7)
    ordinary=lambda nuisance: .4+.12*np.cos(2*np.pi*settings+nuisance)
    candidate=ordinary(.23)
    grid=np.linspace(-.5,.5,2001)
    full_distance=min(np.linalg.norm(candidate-ordinary(q)) for q in grid)
    restricted_distance=min(np.linalg.norm(candidate-ordinary(q)) for q in grid[grid<=.1])

    return {
        'paired_blocks':{'paired_rmse':float(np.sqrt(np.mean((paired-2*delta)**2))),
                         'unpaired_rmse':float(np.sqrt(np.mean((unpaired-2*delta)**2)))},
        'control_variate':{'beta':float(beta),'variance_ratio':float(np.var(corrected)/np.var(signal))},
        'composite_tail':{'concentrations':concentrations.tolist(),'tails':tails.tolist(),'worst':float(max(tails))},
        'spectral_envelope':{'calibration_error':calibration_error,'total_bound':spectral_bound},
        'crosstalk_interval':{'left_bounds':[float(min(inferred[:,0])),float(max(inferred[:,0]))],
                              'width':float(np.ptp(inferred[:,0]))},
        'reset_interaction':{'visibility':float(visibility),'factorized':float(factorized),
                             'log_interaction':float(np.log(visibility/factorized))},
        'holdout_order':{'ordered_error':float(ordered_error),'random_error':float(random_error)},
        'calibration_leakage':{'shared_rmse':float(np.sqrt(np.mean(residual_shared**2))),
                               'independent_rmse':float(np.sqrt(np.mean(residual_independent**2)))},
        'optional_stopping':{'fixed':float(fixed),'optional':float(optional),'experiments':30000},
        'compound_null':{'full_distance':float(full_distance),'restricted_distance':float(restricted_distance)}
    }


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
