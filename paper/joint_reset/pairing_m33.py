"""Exact-law ambiguity, verified with subnormalized density matrices."""
import json
import numpy as np
from compare_m33 import model, TARGET, PI, C, S, MAX, COEF, arc

PROB = np.array([1-PI, PI])


def blocks(shift):
    rho = np.zeros((2,2,2,2,2),complex)  # history, sign, b, row, column
    effect = np.zeros_like(rho)
    for j,t,b,w,r,e in model(False,shift):
        index = (j,int(t>0),int(b>0))
        rho[index] = w*r
        effect[index] = e
    return rho,effect


def replace(x,rate):
    return (1-rate)*x+rate*PROB[:,None,None]*x.sum(axis=2,keepdims=True)


def inverse(x,rate):
    if not 0 <= rate < 1:
        raise ValueError('singular or invalid log channel')
    return (x-rate*replace(x,1))/(1-rate)


def contrast(rho,effect):
    p = np.trace(rho@effect,axis1=-2,axis2=-1).real.sum(axis=(1,2))
    return float(p[0]-p[1])


def check(rate,shift):
    full,e = blocks(shift)
    logged = replace(full,rate)
    hi,lo,prod = [contrast(x,e) for x in (full,logged,replace(full,1))]
    grid = np.linspace(0,rate,101)
    path = [inverse(logged,r) for r in grid]
    def error(r,x):
        return np.max(np.abs(logged-replace(x,r)))
    return dict(replacement=rate,shift=shift,lower=lo,upper=hi,product=prod,
                critical_rate_for_observed_log=(TARGET-lo)/(TARGET-prod),
                min_block_eigenvalue=float(min(np.linalg.eigvalsh(x).min() for x in path)),
                max_relogging_error=float(max(error(r,x) for r,x in zip(grid,path))),
                max_curve_error=float(max(abs(contrast(x,e)-(lo-r*prod)/(1-r))
                                          for r,x in zip(grid,path))),
                beyond_endpoint_eigenvalue=float(np.linalg.eigvalsh(
                    inverse(logged,rate+.001)).min()))


def tuned_shift(rate):
    rho,e = blocks(0.)
    gap = contrast(rho,e)-contrast(replace(rho,1),e)
    return (TARGET-arc()['bound']+rate*gap/2)/C


def run():
    return [check(.5,.0002)]+[check(r,tuned_shift(r)) for r in (.1,.01,.001,.0001)]


def audit(n=10**9, checks=3000, center=None):
    """Design sensitivity for zero errors in six independent validation groups."""
    if center is None:
        center = arc()['bound']
    counts = n*np.array([.90,.09,.01])
    radius = np.sqrt(np.log(2/.04)*np.sum(np.max(COEF,axis=1)**2/counts))
    scale = S*(1-np.cos(MAX)+np.sin(MAX))
    maximum = (TARGET-abs(center)-radius)/scale
    upper = -np.expm1(np.log(.01/6)/checks)
    return dict(per_arm=n,per_cell=checks,center=center,stat_radius=radius,
                error_scale=scale,required_strictly_below=maximum,
                zero_mismatch_limit=upper,combined=abs(center)+radius+scale*upper)


if __name__=='__main__':
    print(json.dumps(dict(paths=run(),audit=audit()),indent=2,allow_nan=False))
