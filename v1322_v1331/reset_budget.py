"""All-event contrast after an independently budgeted joint reset."""
import numpy as np
from scipy.stats import beta

SEED = 132226


def joint_reset_witness():
    # Hidden ordinary bits individually look fresh. Parity still encodes the input.
    even = np.array([.5, 0., 0., .5])
    odd = np.array([0., .5, .5, 0.])
    distance = lambda a, b: float(np.sum(np.abs(a-b))/2)
    parity = np.array([1., 0., 0., 1.])
    joint_distance = distance(even, odd)
    marginal_distance = max(distance(even.reshape(2, 2).sum(i),
                                     odd.reshape(2, 2).sum(i)) for i in (0, 1))

    # In the good reset branch the complete remaining state is input independent.
    # A hidden bypass, detector register or material bit may occupy the bad branch.
    reset_budget, readout_budget = .02, .01
    common = (even+odd)/2
    state0 = (1-reset_budget)*common + reset_budget*even
    state1 = (1-reset_budget)*common + reset_budget*odd
    readout0 = parity*(1-readout_budget/2) + readout_budget/2
    readout1 = parity*(1-readout_budget/2)
    # Mix in an always-click versus never-click detector conditional on setting.
    # Each effect stays within half the readout budget of the common parity effect.
    physical_gap = float(readout0@state0-readout1@state1)
    budget = reset_budget + readout_budget

    trials = 20000
    rng = np.random.default_rng(SEED)
    probabilities = [.53, .47]  # Hypothetical injected contrast. No identity mechanism assumed.
    hits0, hits1 = map(int, rng.binomial(trials, probabilities))
    tail = .025  # Two one-sided exact binomial bounds, Bonferroni at 95%.
    lower0 = float(beta.ppf(tail, hits0, trials-hits0+1)) if hits0 else 0.
    upper1 = float(beta.ppf(1-tail, hits1+1, trials-hits1)) if hits1<trials else 1.
    return dict(marginal_distance=marginal_distance, joint_distance=joint_distance,
                ordinary_gap=physical_gap, ordinary_bound=budget,
                bound_slack=budget-physical_gap,
                trials_per_input=trials, hits=[hits0,hits1],
                injected_gap=probabilities[0]-probabilities[1],
                observed_gap=(hits0-hits1)/trials, lower_gap_95=lower0-upper1)
