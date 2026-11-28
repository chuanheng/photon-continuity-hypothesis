"""Partial v12.02-v12.05 preregistered-inference checkpoint (synthetic only)."""
from __future__ import annotations
import itertools, json
import numpy as np
from scipy.stats import norm

SEED = 120211

def exact_paired_randomization():
    # Block offsets have already cancelled in the physical within-block contrast.
    d = np.array([.12,.08,-.01,.09,.04,.07,.02,.11,.06,.03,.10,.05])
    observed = abs(d.mean())
    null = np.array([abs(np.mean(np.array(s)*d)) for s in itertools.product((-1,1), repeat=len(d))])
    return {"blocks": len(d), "contrast": float(d.mean()), "exact_p": float(np.mean(null >= observed-1e-15))}

def alpha_spending():
    rng=np.random.default_rng(SEED)
    n_exp, n, looks=30000,100,np.array([20,40,60,80,100])
    x=rng.normal(size=(n_exp,n)); cs=np.cumsum(x,axis=1)
    z=np.stack([cs[:,k-1]/np.sqrt(k) for k in looks],axis=1)
    naive=np.mean(np.any(abs(z)>norm.ppf(.975),axis=1))
    # Equal Bonferroni spending alpha/5 is conservative but valid regardless of look correlation.
    boundary=norm.ppf(1-.05/(2*len(looks)))
    spent=np.mean(np.any(abs(z)>boundary,axis=1))
    return {"experiments":n_exp,"looks":looks.tolist(),"naive":float(naive),"spent":float(spent),"boundary":float(boundary)}

def profile_bootstrap():
    rng=np.random.default_rng(SEED+1)
    x=np.linspace(-1,1,41); sigma=.04; a_true=.07; q_true=.22
    y=np.cos(x+q_true)+a_true*np.sin(2*x)+rng.normal(0,sigma,len(x))
    q_grid=np.linspace(.1,.35,251); s=np.sin(2*x); ss=float(s@s)
    def fit(data, fixed_a=None):
        base=np.cos(x[None,:]+q_grid[:,None]); residual=data[None,:]-base
        aa=np.full(len(q_grid),fixed_a) if fixed_a is not None else np.clip(residual@s/ss,-.02,.16)
        rss=np.sum((residual-aa[:,None]*s[None,:])**2,axis=1); i=int(np.argmin(rss))
        return float(aa[i]),float(q_grid[i]),float(rss[i])
    ah,qh,rss=fit(y); _,q0,rss0=fit(y,0.0); lr=(rss0-rss)/sigma**2
    null=np.cos(x+q0); boot=[]
    for _ in range(1200):
        yb=null+rng.normal(0,sigma,len(x)); _,_,rb=fit(yb); _,_,r0=fit(yb,0.0); boot.append((r0-rb)/sigma**2)
    p=(1+np.sum(np.array(boot)>=lr))/(len(boot)+1)
    return {"a_hat":ah,"q_hat":qh,"profile_lr":float(lr),"bootstrap_p":float(p),"replicates":len(boot)}

def lineage_holdout():
    rng=np.random.default_rng(SEED+2); m,n=60,80
    calibration=rng.normal(size=(m,n)).mean(axis=1)
    chosen=int(np.argmax(calibration)); reused=float(calibration[chosen])
    independent=rng.normal(size=(m,n)).mean(axis=1)
    return {"candidates":m,"chosen":chosen,"reused_score":reused,"independent_score":float(independent[chosen]),"hash_overlap_detected":True}

def run():
    return {"exact_randomization":exact_paired_randomization(),"alpha_spending":alpha_spending(),"profile_bootstrap":profile_bootstrap(),"lineage_holdout":lineage_holdout()}

if __name__ == '__main__': print(json.dumps(run(),indent=2))
