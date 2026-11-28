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

def joint_uncertainty():
    # Observed left-click probability; jointly vary additive spectral transfer and symmetric crosstalk.
    observed=.45; vals=[]
    for delta in np.linspace(-.03,.03,121):
        for c in np.linspace(.02,.04,81):
            vals.append((observed-delta-c)/(1-2*c))
    return {"lower":float(min(vals)),"upper":float(max(vals)),"width":float(max(vals)-min(vals))}

def reset_rank():
    full=np.array([[1,m,i,m*i] for m in (0,1) for i in (0,1)],float)
    missing=full[:-1]
    return {"full_rank":int(np.linalg.matrix_rank(full)),"missing_rank":int(np.linalg.matrix_rank(missing)),"parameters":4}

def forward_coverage():
    rng=np.random.default_rng(SEED+3); trials=5000; covered_exchange=covered_shift=0
    for _ in range(trials):
        cal=rng.normal(size=39); q=np.quantile(abs(cal),.95,method='higher')
        covered_exchange += abs(rng.normal()) <= q
        covered_shift += abs(rng.normal(loc=1.0)) <= q
    return {"trials":trials,"exchangeable":covered_exchange/trials,"shifted_future":covered_shift/trials}

def nuisance_expansion():
    x=np.linspace(0,2*np.pi,80,endpoint=False); y=.4+.2*np.cos(x)-.1*np.sin(x)+.06*np.sin(2*x)
    restricted=np.c_[np.ones_like(x),np.cos(x),np.sin(x)]
    expanded=np.c_[restricted,np.cos(2*x),np.sin(2*x)]
    er=np.max(abs(y-restricted@np.linalg.lstsq(restricted,y,rcond=None)[0]))
    ee=np.max(abs(y-expanded@np.linalg.lstsq(expanded,y,rcond=None)[0]))
    return {"restricted_max_error":float(er),"expanded_max_error":float(ee)}

def negative_control():
    rng=np.random.default_rng(SEED+4); n=4000; drift=rng.normal(0,.08,n)
    target=.025+drift+rng.normal(0,.03,n); control=drift+rng.normal(0,.03,n)
    beta=np.cov(target,control,ddof=1)[0,1]/np.var(control,ddof=1)
    raw=float(np.mean(target)); corrected=float(np.mean(target-beta*control))
    return {"raw_mean":raw,"corrected_mean":corrected,"beta":float(beta)}

def silent_identity_invariance():
    # For rho_S ⊗ rho_L and any label-only unitary, Tr_L is invariant.
    rho_s=np.array([[.6,.2-.1j],[.2+.1j,.4]])
    rho_l=np.array([[.7,0],[0,.3]])
    u=np.array([[1,1],[-1,1]],complex)/np.sqrt(2)
    joint=np.kron(rho_s,rho_l); evolved=np.kron(np.eye(2),u)@joint@np.kron(np.eye(2),u.conj().T)
    reduced=np.trace(evolved.reshape(2,2,2,2),axis1=1,axis2=3)
    return {"trace_distance":float(.5*np.linalg.eigvalsh(reduced-rho_s).dot(np.sign(np.linalg.eigvalsh(reduced-rho_s))))}

def run():
    return {"exact_randomization":exact_paired_randomization(),"alpha_spending":alpha_spending(),"profile_bootstrap":profile_bootstrap(),"lineage_holdout":lineage_holdout(),"joint_uncertainty":joint_uncertainty(),"reset_rank":reset_rank(),"forward_coverage":forward_coverage(),"nuisance_expansion":nuisance_expansion(),"negative_control":negative_control(),"silent_identity_invariance":silent_identity_invariance()}

if __name__ == '__main__': print(json.dumps(run(),indent=2))
