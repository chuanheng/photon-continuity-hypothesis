"""M2.1. Random audit vs main, all signs in [-1,1]. Synthetic only."""
import json
from math import cos, sin, radians, log, sqrt, isfinite
from numbers import Integral
import numpy as np

SEED = 132801
ANGLE = radians(3)
S, C = sin(ANGLE), cos(ANGLE)
ALPHA = .025  # two histories combined, one prespecified protocol
N = 200000


def interval(n, main, score, k=1., missing=0, bias=0., alpha=ALPHA):
    """Bound mean target sign on actual main trials. score excludes missing."""
    if not all(isinstance(i, Integral) for i in (n, main, missing)):
        raise ValueError("integer counts required")
    if not (0 < main <= n and 0 <= missing <= n-main and 0 < alpha < 1
            and isfinite(k) and k > 0 and 0 <= bias <= 2
            and abs(score) <= k*(n-main-missing)+1e-8):
        raise ValueError("invalid audit summary")
    r = k*(sqrt(2*n*log(4/alpha)) + missing)/main + bias
    lo, hi = max(-1., score/main-r), min(1., score/main+r)
    if lo > hi:
        raise ValueError("empty confidence set: do not certify")
    return lo, hi


def gap(a, b):
    return max(abs(a[1]-b[0]), abs(b[1]-a[0]))/2


def model(name, sign, t, past, audit):
    """Bloch X,Z conditional on the pre-switch history, except deliberate leak."""
    if name == "feedback":
        return 0*t, t*(.04*sign+.65*past)
    if name == "coherent":
        return 0*t+.8*sign, 0*t
    if name == "variable":
        return 0*t, t*past
    if name == "leak":
        return 0*t, t*sign*(~audit)
    if name == "paired":
        return 0*t, t*.2*sign
    raise ValueError(name)


def arm(rng, name, sign, full, n=N, weighted=False):
    t = rng.choice([-1, 1], size=n)
    audit = rng.random(n) < .5
    # Previous switch only. No knowledge of today's coin in the valid cases.
    past = np.r_[0, 2*audit[:-1].astype(int)-1]
    x, z = model(name, sign, t, past, audit)
    assert np.all(x*x+z*z <= 1)
    # Magnitude known before routing. In the variable case the two histories
    # have the same angle distribution but opposite angle-state association.
    if name == "variable":
        a = np.where(sign*past > 0, ANGLE, 0.)
        c, s = np.cos(a), np.sin(a)
    else:
        c, s = np.full(n, C), np.full(n, S)
    k = C+S if full else (S if weighted else 1.)  # max over [0,3 deg]
    use_x = rng.random(n) < (c/(c+s) if full else 0.)
    mean = np.where(use_x, x, t*z)
    y = 2*(rng.random(n) < (1+mean)/2).astype(int)-1
    weight = c+s if full else (s if weighted else 1.)
    score = float((weight*y)[audit].sum())
    main = int((~audit).sum())
    target = c*x + s*t*z
    hits = int((rng.random(main) < (1+target[~audit])/2).sum())
    return dict(n=n, main=main, x_audits=int((audit & use_x).sum()),
                score=score, sign_interval=interval(n, main, score, k),
                main_hits=hits, oracle_tz=float((t*z)[~audit].mean()),
                oracle_sign=float(target[~audit].mean()))


def study():
    rng = np.random.default_rng(SEED)
    out = dict(seed=SEED, alpha_per_design=ALPHA, n_per_history=N, cases={})
    for name in ("feedback", "paired", "coherent", "leak", "variable"):
        for full in (False, True):
            a, b = [arm(rng, name, sign, full) for sign in (1, -1)]
            g = gap(a["sign_interval"], b["sign_interval"])
            out["cases"][name+("_XZ" if full else "_Z")] = dict(
                arms=[a, b], eta_upper=None if full or name == "leak" else g,
                formal_value=g if full else S*g,
                applicable=(name != "leak" and (full or name not in ("coherent","variable"))),
                oracle_eta=abs(a["oracle_tz"]-b["oracle_tz"])/2,
                oracle_gap=abs(a["oracle_sign"]-b["oracle_sign"])/2,
                observed_gap=a["main_hits"]/a["main"]-b["main_hits"]/b["main"])
    a, b = [arm(rng, "variable", sign, False, weighted=True) for sign in (1, -1)]
    out["cases"]["variable_weighted_Z"] = dict(
        arms=[a,b], eta_upper=None, formal_value=gap(a["sign_interval"], b["sign_interval"]),
        applicable=True, oracle_eta=abs(a["oracle_tz"]-b["oracle_tz"])/2,
        oracle_gap=abs(a["oracle_sign"]-b["oracle_sign"])/2,
        observed_gap=a["main_hits"]/a["main"]-b["main_hits"]/b["main"])
    return out


if __name__ == "__main__":
    print(json.dumps(study(), indent=2, allow_nan=False))
