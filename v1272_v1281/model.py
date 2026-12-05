"""Independent calibration checks for phase transfer, quadrature drift and rearming."""
import json
import numpy as np
from . import extension

SEED = 127281


def phase_transfer():
    # Time-delay distribution is the same for both pulse pairs, but bandwidth differs.
    widths = np.array([.4,1.2])
    delay_sigma = .8
    delay = np.random.default_rng(SEED).normal(0,delay_sigma,120000)
    overlaps = np.exp(-widths[:,None]**2*delay**2)
    theory = 1/np.sqrt(1+2*widths**2*delay_sigma**2)
    return dict(draws=len(delay), mean_overlap2=overlaps.mean(axis=1).tolist(), theory=theory.tolist())


def phase_cycle():
    # Four symmetric phases recover both quadratures and the common offset.
    phase = np.arange(4)*np.pi/2
    amplitude = .08-.05j
    baseline = .37
    first = baseline+np.real(amplitude*np.exp(1j*phase))
    drift = np.array([0.,.01,.02,.03])
    bad = first+drift
    # Reverse physical order for a second sweep so each phase sees matching mean drift.
    paired = (bad+first+drift[::-1])/2
    def invert(response):
        return 2*np.mean(response*np.exp(-1j*phase))
    return dict(unpaired_error=float(abs(invert(bad)-amplitude)),
                paired_error=float(abs(invert(paired)-amplitude)))


def rearm_rank():
    # History-gated observations: no, recent, old, or two independent occupied traps.
    history = np.array([[0,0],[1,0],[0,1],[1,1]],float)
    design = np.c_[np.ones(4),history,history.prod(axis=1)]
    parameters = np.array([.005,.06,.02,-.015])
    values = design@parameters
    without_joint = np.linalg.lstsq(design[:3,:3], values[:3],rcond=None)[0]
    full = np.linalg.solve(design, values)
    return dict(full_rank=int(np.linalg.matrix_rank(design)),
                joint_prediction_error=float(abs(design[3,:3]@without_joint-values[3])),
                joint_interaction=float(full[-1]))


def run():
    models = (phase_transfer, phase_cycle, rearm_rank, extension.independent_resets,
              extension.reset_conditioning, extension.correlated_certificate,
              extension.heldout_clock, extension.detector_transfer,
              extension.profile_safe_margin, extension.confirmation_power)
    return {m.__name__: m() for m in models}


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
