"""Synthetic calibration and falsification design checks; no physical measurements."""
import numpy as np
from scipy.optimize import linprog
from scipy.stats import norm

SEED = 127282
CELLS = np.array([[0, 0], [1, 0], [0, 1], [1, 1]], dtype=float)


def independent_resets():
    # Signs are interventions; m,d are calibrated retained fractions.
    calibration = np.array([[1., 1.], [.15, .94], [.92, .10], [.12, .08]])
    mat = np.c_[np.ones(4), calibration, calibration.prod(axis=1)]
    ctl = np.c_[np.ones(4), CELLS, CELLS.prod(axis=1)]
    truth = np.array([.04, .035, .045, -.02])
    y = mat @ truth
    drop = np.linalg.lstsq(mat[:, :3], y, rcond=None)[0]
    tied = mat[[0, 3]]
    fit = np.linalg.solve(mat, y)
    return dict(independent_rank=int(np.linalg.matrix_rank(mat)),
                tied_rank=int(np.linalg.matrix_rank(tied)),
                additive_max_error=float(np.max(np.abs(mat[:, :3] @ drop - y))),
                fitted=fit.tolist(), nominal_interaction=float(np.linalg.solve(ctl, y)[-1]),
                fitted_max_error=float(np.max(np.abs(fit - truth))))


def reset_conditioning():
    # Independently crossed residual contrasts can be small despite full rank.
    rng = np.random.default_rng(SEED)
    noise = rng.normal(0., .0005, (20000, 4))
    true = np.array([.02, .035, .04, .025])
    records = []
    for contrast in (0.8, 0.08):
        m, d = (.9 - contrast * CELLS).T
        design = np.c_[np.ones(4), m, d, m*d]
        estimates = (noise + design @ true) @ np.linalg.inv(design).T
        weights = np.linalg.inv(design)[-1]
        records.append(dict(contrast=contrast, condition=float(np.linalg.cond(design)),
                            analytic_sd=float(.0005*np.linalg.norm(weights)),
                            simulated_sd=float(estimates[:, -1].std(ddof=1))))
    return dict(draws=len(noise), cases=records)


def correlated_certificate():
    # Differential contrast e1-e2; common Gaussian covariance may cancel or add.
    w = np.array([1., -1.])
    sigma = .008
    out = []
    for rho in (.75, 0., -.75):
        covariance = sigma**2*np.array([[1, rho], [rho, 1]])
        sd = float(np.sqrt(w @ covariance @ w))
        out.append(dict(rho=rho, sd=sd, half_width_95=float(norm.ppf(.975)*sd)))
    # Valid without a Gaussian claim if marginal hard bounds hold simultaneously.
    return dict(cases=out, deterministic_bound=float(np.abs(w) @ np.array([.008, .008])))


def heldout_clock():
    exp = lambda t, tau: np.exp(-np.asarray(t)/tau)
    mix = lambda t: .65*exp(t, 1.5)+.35*exp(t, 6.)
    calibration = float(mix(2.))
    matched_tau = float(-2./np.log(calibration))
    hold = np.array([4., 7., 10.])
    pred = exp(hold, matched_tau)
    return dict(matched_tau=matched_tau, calibration_mismatch=float(abs(exp(2, matched_tau)-calibration)),
                hold_times=hold.tolist(), observed=mix(hold).tolist(), predicted=pred.tolist(),
                max_heldout_residual=float(np.max(abs(mix(hold)-pred))))


def detector_transfer():
    # Gates shift the fraction of latent avalanches in each history class.
    probs = np.array([.006, .055, .028, .066])
    source = np.array([.8, .12, .06, .02])
    target = np.array([.40, .33, .17, .10])
    q_source, q_target = source @ probs, target @ probs
    weights = target/source
    adjusted = (source*weights) @ probs
    # Setting perturbation invalidates the stable conditional response assumption.
    conditional_shift = np.array([0., .01, 0., .015])
    return dict(source=float(q_source), target=float(q_target), transported=float(adjusted),
                marginal_error=float(q_target-q_source),
                conditional_shift_error=float(target @ conditional_shift),
                max_weight=float(weights.max()))


def profile_safe_margin():
    # Two held-out contrasts share bounded ordinary parameters. Candidate is a
    # stipulated response vector, not an identity coupling derived from physics.
    A = np.array([[1., .4], [.3, 1.]])
    y = np.array([.039, .048])
    tol = np.array([.004, .004])
    template = np.array([.5, 1.])
    out = []
    for limit in (.025, .05):
        hull = np.c_[A, template]
        args = dict(A_ub=np.r_[hull, -hull], b_ub=np.r_[y+tol, -y+tol],
                    bounds=[(0, limit), (0, limit), (0, .1)], method="highs")
        lo = linprog([0, 0, 1], **args)
        hi = linprog([0, 0, -1], **args)
        if not (lo.success and hi.success):
            raise ValueError("Synthetic constraints must be feasible.")
        out.append(dict(ordinary_upper=limit, interval=[float(lo.x[-1]), float(hi.x[-1])],
                        minimum_witness=lo.x.tolist()))
    return dict(cases=out, tolerance=tol.tolist())


def confirmation_power():
    # Known Gaussian SD, one pre-registered contrast; same calibration bias
    # enters both the one-sided critical value and the least-favorable alternative.
    alpha = .05
    effect, noise_sd, bias_bound = .025, .06, .009
    rng = np.random.default_rng(SEED + 1)
    samples = rng.standard_normal(100000)
    out = []
    for n in (48, 192, 768):
        se = noise_sd/np.sqrt(n)
        crit = bias_bound+norm.ppf(1-alpha)*se
        least_alt = effect-bias_bound
        out.append(dict(n=n, critical=float(crit), robust_power=float(norm.sf((crit-least_alt)/se)),
                        simulated_power=float(np.mean(least_alt + se*samples > crit)),
                        nominal_power=float(norm.sf(norm.ppf(1-alpha)-effect/se)),
                        simulated_type1_at_bound=float(np.mean(bias_bound + se*samples > crit))))
    return dict(cases=out, draws=len(samples), effect=effect, bias_bound=bias_bound)
