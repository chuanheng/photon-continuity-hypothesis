"""v13.22–v13.27 ordinary optics and measurement counterexamples."""
import json
import numpy as np
from .reset_budget import joint_reset_witness
from .joint_calibration import joint_calibration

SEED=132225


def spectral_amplitude_vs_phase():
    p=np.array([.75,.20,.05]); q=np.array([.10,.20,.70])
    b=float(np.dot(np.sqrt(p),np.sqrt(q)))
    # Largest possible modulus for any phase profile at fixed p,q.
    phase=np.linspace(0.,2*np.pi,1001)
    weights=np.sqrt(p*q)
    overlaps=weights[0]+weights[1]*np.exp(1j*phase)+weights[2]*np.exp(-1j*phase)
    return dict(unit_phase_bound=b*b,grid_max=float(np.max(np.abs(overlaps)**2)),
                uncorrected_visibility=float(abs(weights[0]+1j*weights[1]-1j*weights[2])**2))


def ratio_pilot_bias():
    # Signal and independent noisy gain measured in holdout blocks. Ratios
    # need to retain the gain denominator/noise policy chosen before outcomes.
    rng=np.random.default_rng(SEED)
    n=150000
    numerator=.032
    gains=rng.choice([.55,1.05],size=n)
    return dict(replicates=n,rating_gain=.8,
                plug_in=numerator/.8,expected_ratio=numerator*(1/.55+1/1.05)/2,
                mean_ratio=float(np.mean(numerator/gains)),
                harmonic_gain=2/(1/.55+1/1.05))


def erasure_joint_observation():
    # Standard quantum erasure channel: success probability e, successful
    # qubit undergoes phase flip p. Failed events occupy orthogonal vacuum.
    p0,p1=.05,.05
    eta0,eta1=.82,.31
    good=np.array([1.,1.])/np.sqrt(2)
    bad=np.array([1.,-1.])/np.sqrt(2)
    def state(e,p):
        rho=np.zeros((3,3))
        rho[:2,:2]=e*((1-p)*np.outer(good,good)+p*np.outer(bad,bad))
        rho[-1,-1]=1-e
        return rho
    a,b=state(eta0,p0),state(eta1,p1)
    eig=np.linalg.eigvalsh(a-b)
    return dict(heralded_fidelities=[float(good@r[:2,:2]@good/np.trace(r[:2,:2])) for r in [a,b]],
                unconditional_trace_distance=float(np.sum(abs(eig))/2),
                rates=[eta0,eta1])


def detector_swap_interaction():
    # Physical states x and detectors d are independently switchable.
    # Standard count model includes a detector-by-state mismatch.
    x=np.array([0,0,1,1],float); d=np.array([0,1,0,1],float)
    truth=np.array([.08,.03,.015,-.040])
    D=np.c_[np.ones(4),x,d,x*d]; y=D@truth
    saturated=np.linalg.solve(D,y)
    additive=D[:,:3]@np.linalg.lstsq(D[:,:3],y,rcond=None)[0]
    return dict(readouts=y.tolist(),interaction=float(saturated[-1]),
                additive_max_error=float(max(abs(y-additive))),
                setting_gaps=[float(y[2]-y[0]),float(y[3]-y[1])])


def run():
    return {m.__name__:m() for m in (spectral_amplitude_vs_phase,ratio_pilot_bias,
                                     erasure_joint_observation,detector_swap_interaction,
                                     joint_reset_witness,joint_calibration)}


if __name__=='__main__':
    print(json.dumps(run(),indent=2))
