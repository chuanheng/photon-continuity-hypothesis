"""Synthetic tests of optical and instrument confounders."""
import json
import numpy as np
from scipy.optimize import lsq_linear
from scipy.special import ndtr

SEED = 126271


def detection_window():
    rng = np.random.default_rng(SEED)
    tau, sigma, edge = 1., .4, .5
    count = 180000
    times = rng.exponential(tau,count) + rng.normal(0,sigma,count)
    cdf = lambda t: ndtr(t/sigma)-np.exp(-t/tau+sigma**2/(2*tau**2))*ndtr(t/sigma-sigma/tau)
    return dict(count=count, measured=float(np.mean((times>=0)&(times<=edge))),
                analytic=float(cdf(edge)-cdf(0)), ideal=float(1-np.exp(-edge)))


def independent_dephasing():
    # Lindblad equivalent: damping shrinks amplitude by sqrt(eta), Z flip by 1-2p.
    state = np.ones((2,2))/2
    t, t1, tphi = 3., 5., 4.
    eta = np.exp(-t/t1)
    p = (1-np.exp(-t/tphi))/2
    k0 = np.diag([1,np.sqrt(eta)])
    k1 = np.array([[0,np.sqrt(1-eta)],[0,0]])
    damped = k0@state@k0 + k1@state@k1.T
    z = np.diag([1,-1])
    out = (1-p)*damped + p*z@damped@z
    return dict(population=float(2*out[1,1]), coherence=float(2*out[0,1]),
                coherence_no_dephasing=float(np.sqrt(eta)), trace_error=float(abs(out.trace()-1)))


def reference_reversal():
    desired, leakage = .23+.12j, .11-.07j
    signs = np.array([-1,1])
    fields = desired*signs + leakage
    return dict(odd_real=float((signs@fields/2).real), even_real=float(fields.mean().real),
                single_setting_real=float(fields[1].real), power_odd=float(signs@(abs(fields)**2)/2))


def shared_background():
    rng = np.random.default_rng(SEED+1)
    count = 150000
    common = rng.poisson(.08,count)
    x = common+rng.poisson(.20,count)
    y = common+rng.poisson(.35,count)
    return dict(count=count, covariance=float(np.mean((x-x.mean())*(y-y.mean()))),
                independently_shifted=float(np.mean((x-x.mean())*(np.roll(y,1)-y.mean()))), exact=.08)


def reversal_hysteresis():
    x = np.tile([1,1,-1,-1],16)
    prev = np.roll(x,1)
    direction = x-prev
    y = .18*x+.06*direction
    fitted = np.linalg.lstsq(np.column_stack((x,direction)),y,rcond=None)[0]
    return dict(naive=float(x@y/(x@x)), direct=float(fitted[0]), slew=float(fitted[1]))


def chirped_overlap():
    sigma, chirp = 1., 1.3
    freq = np.linspace(-9,9,20001)
    density = np.exp(-freq**2/2)/np.sqrt(2*np.pi)
    overlap = np.trapezoid(density*np.exp(.5j*chirp*freq**2),freq)
    theory = 1/np.sqrt(1+(chirp*sigma**2)**2)
    return dict(overlap2=float(abs(overlap)**2), theory=float(theory),
                hom_coincidence=float((1-abs(overlap)**2)/2))


def dark_loss_inversion():
    dark, efficiency, occupied = .04,.22,.3
    measured = 1-(1-dark)*(1-efficiency*occupied)
    return dict(click=float(measured), inverse=float((measured-dark)/(efficiency*(1-dark))),
                naive=float(measured/efficiency), sensitivity=1/(efficiency*(1-dark)))


def monitor_conditioning():
    brightness = np.array([.05,.35])
    weights = np.array([.7,.3])
    selected = weights*brightness/(weights@brightness)
    # Distinct gates in the same block are conditionally independent given brightness.
    return dict(unconditional=float(weights@brightness), conditioned=float(selected@brightness),
                bright_weight=float(selected[1]))


def extinction_bound():
    ratio, main = 1e-4,.7
    leaked = ratio*main
    return dict(power_leak=leaked, maximum_shift=leaked+2*np.sqrt(leaked*main),
                minimum_shift=leaked-2*np.sqrt(leaked*main))


def joint_heldout_fit():
    # Shared ordinary parameters: contrast, drift and independently bounded leakage.
    design = np.array([[1,0,1],[1,1,1],[1,2,-1],[1,3,-1],[1,4,1],[1,5,-1]],float)
    true = np.array([.25,.025,.035])
    outcomes = design@true
    constrained = lsq_linear(design[:4],outcomes[:4],bounds=([0.,0.,0.],[1.,.1,.02]))
    expanded = lsq_linear(design[:4],outcomes[:4],bounds=([0.,0.,0.],[1.,.1,.05]))
    return dict(restricted_holdout=float(max(abs(design[4:]@constrained.x-outcomes[4:]))),
                expanded_holdout=float(max(abs(design[4:]@expanded.x-outcomes[4:]))),
                fitted_leakage=float(expanded.x[2]))


def run():
    return {m.__name__:m() for m in (detection_window, independent_dephasing, reference_reversal,
            shared_background, reversal_hysteresis, chirped_overlap, dark_loss_inversion,
            monitor_conditioning, extinction_bound, joint_heldout_fit)}


if __name__ == "__main__":
    print(json.dumps(run(),indent=2))
