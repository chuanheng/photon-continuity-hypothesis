"""Finite operational checks for rounds 12.35–12.41."""
import numpy as np
from scipy.optimize import linprog

SEED = 123242
X = np.array([[0, 1], [1, 0]])
Y = np.array([[0, -1j], [1j, 0]])
Z = np.diag([1, -1])
I = np.eye(2)


def dilation_memory():
    # First CNOT copies the optical rail into a material qubit.
    cnot = np.eye(4)[[0, 1, 3, 2]]
    plus = np.ones(2) / np.sqrt(2)
    joint = cnot @ np.kron(plus, [1, 0])
    early = joint.reshape(2, 2) @ joint.reshape(2, 2).T
    reset = np.kron(early, np.diag([1, 0]))
    echo = cnot @ joint
    readout = np.kron(X, I)
    return dict(first_dephasing_error=float(np.max(abs(early-I/2))),
                persistent=float(echo @ readout @ echo),
                refreshed=float(np.trace(readout @ cnot @ reset @ cnot)))


def detuned_transfer():
    # Two-level passive exchange in the one-excitation rotating frame.
    from scipy.linalg import expm

    coupling, detuning = .4, 1.2
    hamiltonian = (detuning/2)*Z + coupling*X
    omega = np.hypot(detuning/2, coupling)
    times = np.linspace(0, np.pi/omega, 201)
    numerical = np.array([abs(expm(-1j*t*hamiltonian)[1, 0])**2 for t in times])
    theory = (coupling/omega)**2 * np.sin(omega*times)**2
    return dict(peak=float(numerical.max()), max_error=float(np.max(abs(theory-numerical))),
                resonant_peak=float(abs(expm(-1j*np.pi*X/2)[1, 0])**2))


def instrument_span():
    states = [(I+Z)/2, (I-Z)/2, (I+X)/2, (I+Y)/2]
    # Measure-and-reprepare branches have Choi operators E^T ⊗ rho.
    branches = np.array([np.kron(effect.T, state).ravel() for effect in states for state in states])
    deterministic = branches.reshape(4, 4, 16)[:2].sum(axis=0)
    # Complete the TP span with positively perturbed depolarizing channels.
    paulis = [I, X, Y, Z]
    tp = np.array([(np.eye(4)/2 + .1*np.kron(a.T, b)).ravel()
                   for a in paulis for b in paulis[1:]])
    tp = np.vstack([(np.eye(4)/2).ravel(), tp, deterministic])
    invisible = np.kron(Z, I)
    return dict(branch_rank=int(np.linalg.matrix_rank(branches)),
                tp_rank=int(np.linalg.matrix_rank(tp)),
                tp_invisible=float(np.max(abs(tp.conj() @ invisible.ravel()))),
                branch_visible=float(np.max(abs(branches.conj() @ invisible.ravel()))))


def bounded_mixture():
    # A common ordinary mixture must fit all settings, with independent bounded readout error.
    a = np.array([[.2, .6, .4], [.3, .5, .7], [.7, .3, .5]])
    target = np.array([.39, .45, .64])
    eps = np.array([.01, .02, .01])
    design = np.column_stack([a, -np.ones(3)])
    fit = linprog([0, 0, 0, 1], A_ub=np.vstack([design, np.column_stack([-a, -np.ones(3)])]),
                  b_ub=np.r_[target+eps, -target+eps], A_eq=[[1, 1, 1, 0]],
                  b_eq=[1], bounds=[(0, None)]*4, method="highs")
    if not fit.success:
        raise RuntimeError(fit.message)
    # Settings 1 and 3 sum to .9 for every atom.
    dual_bound = max(0., (target[0]+target[2]-.9-eps[0]-eps[2])/2)
    return dict(radius=float(fit.fun), witness=float(dual_bound),
                primal_dual_gap=float(abs(fit.fun-dual_bound)),
                individually_in_range=bool(np.all((a.min(1)<=target)&(target<=a.max(1)))))


def erasure_identification():
    # Same accepted distribution, distinct heralding efficiency.
    first = np.array([.18, .12, .70])
    second = np.array([.36, .24, .40])
    return dict(conditioned_distance=float(.5*np.sum(abs(first[:2]/first[:2].sum()-second[:2]/second[:2].sum()))),
                full_distance=float(.5*np.sum(abs(first-second))))


def correlated_calibration():
    rng = np.random.default_rng(SEED)
    correlation = .9
    draws = rng.multivariate_normal([0, 0], [[1, correlation], [correlation, 1]], size=40000)
    difference = draws[:, 0]-draws[:, 1]
    total = draws.sum(axis=1)
    return dict(draws=len(draws), differential_variance=float(difference.var()),
                common_variance=float(total.var()),
                differential_theory=2*(1-correlation), common_theory=2*(1+correlation))


def multiphoton_phase():
    # One-photon calibration cannot see N(N-1)/2. On |0>+|2>, phase-sensitive readout can.
    from scipy.linalg import expm

    photon_number = np.diag(np.arange(3))
    kerr = photon_number @ (photon_number-np.eye(3))/2
    state = np.array([1, 0, 1])/np.sqrt(2)
    phase = .63
    propagated = expm(-1j*phase*kerr) @ state
    reference = state.conj() @ propagated
    # An ordinary Kerr term with the same coefficient agrees on both measured sectors.
    ordinary = np.diag(np.exp(-1j*phase*np.array([0, 0, 1])))
    return dict(single_sector_phase=float(kerr[1, 1]), vacuum_two_fringe=float(abs(reference)**2),
                standard_residual=float(np.max(abs(propagated-ordinary @ state))))


def run_extension():
    return {model.__name__: model() for model in (
        dilation_memory, detuned_transfer, instrument_span, bounded_mixture,
        erasure_identification, correlated_calibration, multiphoton_phase,
    )}
