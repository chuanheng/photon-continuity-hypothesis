"""Equal calibration cost, synthetic qubits. Run in paper/joint_reset."""
import json
import platform
from math import sin, cos, log, sqrt
import numpy as np
import scipy
from scipy.special import betaincinv
from proof_m31 import A, MAX, TARGET, arc, construction, independent_phase, moments

SEED, REPS, ALPHA = 132833, 10000, .05
BUDGETS = (10**7, 10**8, 10**9, 3*10**9)  # per history
C, S = cos(A), sin(A)
PI = arc()['weight']
# Columns index (t,b) = (-,0), (+,0), (-,MAX), (+,MAX).
MASS = np.repeat([1-PI, PI], 2)/2
COEF = np.repeat([[C,C], [S,S*cos(MAX)], [0,S*sin(MAX)]], 2, axis=1)
MARG = COEF @ MASS
SCENARIOS = (('independent', True, 0., 0.), ('coupled', False, 0., 0.),
             ('stress', False, .0002, 0.), ('bad_log', False, .0002, .5))


def model(independent=False, shift=0.):
    for j,t,b,w,r,e in (independent_phase() if independent else construction()):
        state = r + (1-j)*np.diag([-shift,shift])
        if np.linalg.eigvalsh(state).min() < -1e-13:
            raise ValueError('invalid state')
        yield j,t,b,w,state,e


def experiment(independent, shift, error):
    """Replace b in the log alone by a fresh independent draw with probability error."""
    if not 0 <= error <= 1:
        raise ValueError('invalid probability')
    rows = list(model(independent, shift))
    direct = moments(rows)[:,-1]
    law = np.zeros((2,3,4,2))  # history, basis, recorded label, outcome
    for j,t,b,w,r,_ in rows:
        plus = np.array([r[1,1].real,.5+r[1,0].real,.5+t*r[1,0].imag])
        for i,prob in enumerate((1-PI, PI)):
            a = w*((1-error)*(i == int(b>0)) + error*prob)
            law[j,:,2*i+int(t>0)] += a*np.stack([1-plus,plus],axis=1)
    return float(direct[0]-direct[1]),law


def mean(law,coef):
    joint = law[:,:,:,1]-np.array([0,.5,.5])[None,:,None]*law.sum(axis=3)
    return float(np.sum((joint[0]-joint[1])*coef))


def weights(rate):
    if not 0 <= rate < 1:
        raise ValueError("lost identification")
    return (COEF-rate*MARG[:,None])/(1-rate)


def pooled(counts,ns,coef):
    # Pool all shots within each basis after assigning each shot a score.
    signed = counts[...,1]-np.array([0.,.5,.5])[None,:,None]*counts.sum(axis=-1)
    center = (((signed[:,0]-signed[:,1])*coef).sum(axis=-1)/ns).sum(axis=-1)
    width = np.max(abs(coef),axis=1)
    radius = sqrt(log(2/ALPHA)*np.sum(width**2/ns))
    return center-radius,center+radius


def exact_cells(k,n,w):
    tail = ALPHA/(2*len(w))
    # Simultaneous exact binomial intervals using Bonferroni.
    lo = np.where(k==0,0.,betaincinv(np.maximum(1,k),n-k+1,tail))
    hi = np.where(k==n,1.,betaincinv(k+1,np.maximum(1,n-k),1-tail))
    return (np.where(w>0,lo,hi)@w,np.where(w>0,hi,lo)@w)


def merged_cp(counts):
    # Ignore labels only when the score is constant across those labels.
    blocks = np.stack([counts[:,:,0].sum(axis=2),counts[:,:,1,:2].sum(axis=2),
                       counts[:,:,1,2:].sum(axis=2),counts[:,:,2,2:].sum(axis=2)],axis=2)
    v = np.array([C,S*(1-PI),S*PI*cos(MAX),S*PI*sin(MAX)])
    flat = blocks.reshape(len(counts),8,2)
    return exact_cells(flat[...,1],flat.sum(axis=-1),np.r_[v,-v])


def stratified(counts):
    # Poststratify with known masses. Empty cells get the full [0,1].
    weights_cell = np.array([1,-1])[:,None,None]*COEF*MASS
    mask = weights_cell != 0
    w = weights_cell[mask]
    n = counts.sum(axis=-1)[:,mask]
    k = counts[...,1][:,mask]
    cp = exact_cells(k,n,w)
    # Conditional Hoeffding for the same cells, using a single contrast.
    den = np.maximum(n,1)
    mid = np.where(n>0,k/den,.5)@w
    radius = np.sqrt(.5*log(2/ALPHA)*np.where(n>0,w**2/den,0).sum(axis=1))
    radius += .5*((n==0)@abs(w))
    return {'strata_CP':cp,'strata_H':(mid-radius,mid+radius)}


def summary(lo,hi,truth):
    ok = np.maximum(abs(lo),abs(hi)) < TARGET
    return dict(covered=int(((lo<=truth)&(truth<=hi)).sum()),
                certified=int(ok.sum()), mean_width=float((hi-lo).mean()),
                wrong_decisions=int((ok != (abs(truth)<TARGET)).sum()))


def sample(law,n,rng,reps):
    ns = np.array([90,9,1])*n//100
    if ns.sum()!=n or min(ns)<1:
        raise ValueError('use a positive multiple of 100')
    return ns,np.stack([rng.multinomial(int(ns[b]),law[j,b].ravel(),size=reps)
                        for j in range(2) for b in range(3)],axis=1).reshape(reps,2,3,4,2)


def benchmark(law,truth,rate,n,rng,reps):
    ns,x = sample(law,n,rng,reps)
    ci = stratified(x)
    ci['merged_CP'] = merged_cp(x)
    ci['paired_H'] = pooled(x,ns,COEF)
    ci['product_H'] = pooled(x,ns,MARG[:,None])
    if rate:
        ci['oracle_H'] = pooled(x,ns,weights(rate))
        lo,hi = ci['paired_H']
        delta = S*rate*(1-cos(MAX)+sin(MAX))
        ci['bounded_H'] = lo-delta,hi+delta
    return {name:summary(*interval,truth) for name,interval in ci.items()}


def reduction(limit):
    a = arc(limit)
    eps = sin(limit/4)**2
    x = a['projection']/a['radius']
    assert eps <= (1-x)/2
    return a['radius']*((1-2*eps)*x+2*sqrt(eps*(1-eps)*(1-x*x)))


def run():
    rng = np.random.default_rng(SEED)
    out = dict(seed=SEED,reps=REPS,alpha=ALPHA,budget=TARGET,
               python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,
               reduction_error=max(abs(reduction(b)-arc(b)['transverse'])
                                   for b in np.linspace(0,MAX,1001)),cases={})
    for name,ind,shift,rate in SCENARIOS:
        truth,law = experiment(ind,shift,rate)
        pooled_mean = mean(law,MARG[:,None])
        out['cases'][name]=dict(truth=truth,logged=mean(law,COEF),product=pooled_mean,
            replacement_rate=rate,shift=shift,corrected=mean(law,weights(rate)),
            per_arm={str(n):benchmark(law,truth,rate,n,rng,REPS) for n in BUDGETS})
    return out


if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))
