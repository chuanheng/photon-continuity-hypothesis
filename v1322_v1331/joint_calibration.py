"""v13.27: synthetic positive controls and finite-alphabet calibration."""
import math
import numpy as np

SEED = 132227


def tv(a, b):
    return float(np.abs(np.asarray(a) - np.asarray(b)).sum() / 2)


def multinomial_tv_upper(a, b, alpha):
    """Independent draws within/between arms, fixed four-cell alphabet."""
    a, b = np.asarray(a), np.asarray(b)
    if a.shape != (4,) or b.shape != (4,) or min(a.sum(), b.sum()) <= 0:
        raise ValueError("need two nonempty four-cell count vectors")
    if not 0 < alpha < 1 or (a < 0).any() or (b < 0).any():
        raise ValueError("invalid counts or alpha")
    radius = math.sqrt(.5 * (1/a.sum() + 1/b.sum()) * math.log(14/alpha))
    empirical = tv(a/a.sum(), b/b.sum())
    return empirical, radius, min(1., empirical+radius)


def transport(covered_upper, uncovered):
    """Common target mixture weights; bound distinct setting weights separately."""
    if not (0 <= covered_upper <= 1 and 0 <= uncovered <= 1):
        raise ValueError("inputs must be probabilities")
    return (1-uncovered)*covered_upper + uncovered


def coherent_witness():
    plus = np.array([1., 0., 0., 1.])/np.sqrt(2)
    minus = np.array([1., 0., 0., -1.])/np.sqrt(2)
    delta = np.outer(plus, plus) - np.outer(minus, minus)
    return dict(count_basis_tv=tv(plus**2, minus**2),
                trace_distance=float(np.abs(np.linalg.eigvalsh(delta)).sum()/2),
                coherent_projection_gap=float(abs(plus @ plus)**2-abs(plus @ minus)**2))


def joint_calibration():
    rng = np.random.default_rng(SEED)
    alpha, target, n = .005, .005, 100000
    p = np.full(4, .25)
    shift = .02/4*np.array([1., -1., -1., 1.])
    a = rng.multinomial(n, p)
    b = rng.multinomial(n, p)
    c = rng.multinomial(n, p+shift)
    d = rng.multinomial(n, p-shift)
    ac, ar, au = multinomial_tv_upper(a,b,alpha)
    ic, ir, _ = multinomial_tv_upper(c,d,alpha)
    return dict(seed=SEED, alpha_per_condition=alpha, per_arm=n,
                null_counts=[a.tolist(),b.tolist()], injection_counts=[c.tolist(),d.tolist()],
                null_empirical_tv=ac, radius=ar, null_tv_upper=au,
                minimum_per_arm_if_empirical_zero=math.ceil(math.log(14/alpha)/target**2),
                injection_true_tv=tv(p+shift,p-shift), injection_empirical_tv=ic,
                injection_tv_interval=[max(0.,ic-ir),min(1.,ic+ir)],
                injection_marginal_tvs=[tv((p+shift).reshape(2,2).sum(axis=i),
                                           (p-shift).reshape(2,2).sum(axis=i)) for i in (0,1)],
                transport_if_covered_at_budget=transport(.005,.004),
                coherent=coherent_witness())
