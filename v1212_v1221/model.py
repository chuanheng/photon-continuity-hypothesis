"""Partial v12.12-v12.14 power and sequential-robustness audit."""
from __future__ import annotations
import json, math
import numpy as np
from scipy.stats import norm

SEED=121221

def systematic_mde():
    systematic=.033; target=.08; sigma=.10; alpha=.05; power=.80
    stochastic_margin=target-systematic
    n=math.ceil(((norm.ppf(1-alpha/2)+norm.ppf(power))*sigma/stochastic_margin)**2)
    impossible_below=2*systematic
    return {"systematic_half_width":systematic,"target":target,"stochastic_margin":stochastic_margin,"n":n,"two_model_separation_floor":impossible_below}

def paired_power():
    rng=np.random.default_rng(SEED); experiments=20000; blocks=24; effect=.035
    drift=rng.normal(0,.08,(experiments,blocks)); ea=rng.normal(0,.06,(experiments,blocks)); eb=rng.normal(0,.06,(experiments,blocks))
    paired=effect+ea-eb
    independent=effect+drift+ea-rng.normal(0,.08,(experiments,blocks))-eb
    zp=paired.mean(1)/(paired.std(1,ddof=1)/np.sqrt(blocks)); zi=independent.mean(1)/(independent.std(1,ddof=1)/np.sqrt(blocks))
    return {"experiments":experiments,"paired_power":float(np.mean(zp>norm.ppf(.95))),"unpaired_power":float(np.mean(zi>norm.ppf(.95)))}

def ar1_sequential():
    rng=np.random.default_rng(SEED+1); experiments=30000; n=100; rho=.65
    innovations=rng.normal(size=(experiments,n)); x=np.zeros_like(innovations); x[:,0]=innovations[:,0]/np.sqrt(1-rho*rho)
    for t in range(1,n): x[:,t]=rho*x[:,t-1]+innovations[:,t]
    looks=np.array([20,40,60,80,100]); cs=np.cumsum(x,axis=1); boundary=norm.ppf(1-.05/(2*len(looks)))
    naive=np.stack([cs[:,k-1]/np.sqrt(k/(1-rho*rho)) for k in looks],1)
    # Exact finite-n variance of AR(1) partial sum with stationary marginal variance 1/(1-rho^2).
    variances=[]
    for k in looks:
        variances.append((k+2*sum((k-h)*rho**h for h in range(1,k)))/(1-rho*rho))
    corrected=np.stack([cs[:,k-1]/np.sqrt(v) for k,v in zip(looks,variances)],1)
    return {"rho":rho,"experiments":experiments,"naive_false_positive":float(np.mean(np.any(abs(naive)>boundary,1))),"corrected_false_positive":float(np.mean(np.any(abs(corrected)>boundary,1))),"boundary":float(boundary)}

def run(): return {"systematic_mde":systematic_mde(),"paired_power":paired_power(),"ar1_sequential":ar1_sequential()}
if __name__=='__main__': print(json.dumps(run(),indent=2))
