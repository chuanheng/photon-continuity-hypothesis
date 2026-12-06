"""v12.95: finite-horizon negative-control calibration, all data synthetic."""
import numpy as np

SEED = 129501
N, DAYS, START, LAMBDA = 100000, 8, 2, .30
DAY_SD = np.sqrt(.025**2 + .012**2/4 + .015**2/24)


def _paths(seed, rho):
    z = np.random.default_rng(seed).standard_normal((N, DAYS))
    for j in range(1, DAYS):
        z[:, j] = rho*z[:, j-1] + np.sqrt(1-rho*rho)*z[:, j]
    return z


def _charts(z):
    smooth = np.empty_like(z)
    smooth[:, 0] = LAMBDA*z[:, 0]
    for j in range(1, DAYS):
        smooth[:, j] = LAMBDA*z[:, j] + (1-LAMBDA)*smooth[:, j-1]
    return np.stack((z, smooth), axis=0)


def _calibrate(z, q):
    return np.quantile(np.abs(_charts(z)).max(axis=2), q, axis=1, method='higher')


def _null_rate(z, threshold):
    return np.mean((abs(_charts(z))>threshold[:,None,None]).any(axis=2), axis=1)


def _post_alarm(chart, template, thresholds, amplitude):
    """Unconditional: no alarm before day 3 and at least one after injection."""
    crossed = abs(chart + template * amplitude) > thresholds[:,None,None]
    return np.mean(~crossed[:, :, :START].any(axis=2) & crossed[:, :, START:].any(axis=2), axis=1)


def _sensitivity(z, threshold):
    chart = _charts(z)
    trends = (np.r_[np.zeros(START), np.ones(DAYS-START)],
              np.r_[np.zeros(START), np.linspace(1/(DAYS-START),1,DAYS-START)])
    # Evaluate a predeclared finite grid rather than assume monotonicity of a
    # two-sided crossing probability for individual paths.
    grid = np.arange(0, .10001, .001)
    answer = {}
    for kind, trend in zip(('step', 'ramp'), trends):
        response = _charts(trend[None,:])/DAY_SD
        power = np.stack([_post_alarm(chart, response, threshold, a) for a in grid])
        hits = [np.flatnonzero(power[:, k] >= .8) for k in range(2)]
        answer[kind] = {
            'power_at_3pp': power[30].tolist(),
            'first_grid_amplitude_at_80pct': [
                float(grid[x[0]]) if len(x) else None
                for x in hits]
        }
    return answer


def negative_control():
    ss = np.random.SeedSequence(SEED).spawn(8)
    independent_train = _paths(ss[0], 0.)
    correlated_train = _paths(ss[1], .5)
    independent_holdout = _paths(ss[2], 0.)
    correlated_holdout = _paths(ss[3], .5)
    independent_limit = _calibrate(independent_train, .95)
    correlated_limit = _calibrate(correlated_train, .95)
    train_grid = (0., .25, .5)
    limits = (_calibrate(independent_train, .955),
              _calibrate(_paths(ss[4], .25), .955),
              _calibrate(correlated_train, .955))
    envelope = np.max(limits, axis=0)
    validation_rhos = (0., .125, .25, .375, .5)
    validation = (independent_holdout, _paths(ss[5], .125), _paths(ss[6], .25),
                  _paths(ss[7], .375), correlated_holdout)
    return dict(paths_per_split=N, days=DAYS, day_sd=float(DAY_SD),
                charts=['daily','ewma'], thresholds_independent=independent_limit.tolist(),
                thresholds_correlated=correlated_limit.tolist(),
                iid_false_alarm=_null_rate(independent_holdout, independent_limit).tolist(),
                correlated_unadjusted=_null_rate(correlated_holdout, independent_limit).tolist(),
                correlated_adjusted=_null_rate(correlated_holdout, correlated_limit).tolist(),
                envelope_training_rhos=train_grid, envelope_limits=envelope.tolist(),
                envelope_holdout={str(r):_null_rate(z,envelope).tolist() for r,z in zip(validation_rhos,validation)},
                independent_sensitivity=_sensitivity(independent_holdout, independent_limit),
                correlated_sensitivity=_sensitivity(correlated_holdout, correlated_limit))
