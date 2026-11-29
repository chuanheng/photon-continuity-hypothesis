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

def profile_bootstrap_coverage():
    """Parametric-bootstrap Monte Carlo coverage with a profiled phase nuisance."""
    rng=np.random.default_rng(SEED+2); x=np.linspace(-1,1,41); q0=.22; a0=.05; sigma=.05
    qgrid=np.linspace(.10,.34,121); s=np.sin(2*x); ss=float(s@s); trials=1600; ah=[]
    for _ in range(trials):
        y=np.cos(x+q0)+a0*s+rng.normal(0,sigma,len(x))
        residual=y[None,:]-np.cos(x[None,:]+qgrid[:,None])
        avec=residual@s/ss; rss=np.sum((residual-avec[:,None]*s)**2,axis=1)
        ah.append(float(avec[np.argmin(rss)]))
    errors=np.array(ah)-a0; lo,hi=np.quantile(errors,[.025,.975])
    coverage=float(np.mean((np.array(ah)-hi<=a0)&(a0<=np.array(ah)-lo)))
    return {"trials":trials,"a_true":a0,"mean_hat":float(np.mean(ah)),"bootstrap_error_quantiles":[float(lo),float(hi)],"coverage":coverage}

def negative_control_contamination():
    rng=np.random.default_rng(SEED+3); n=12000; x=rng.choice((-1.,1.),n); drift=rng.normal(0,.08,n); theta=.05
    def estimate(lam):
        target=theta*x+drift+rng.normal(0,.03,n); control=lam*theta*x+drift+rng.normal(0,.03,n)
        beta=np.cov(target,control,ddof=1)[0,1]/np.var(control,ddof=1)
        return float(np.mean(x*(target-beta*control)))
    clean=estimate(0.0); contaminated=estimate(.4)
    return {"theta":theta,"clean_estimate":clean,"contaminated_estimate":contaminated,"attenuation":contaminated/clean}

def replicated_factorial_power():
    rng=np.random.default_rng(SEED+4); experiments=16000; sigma=.08; interaction=.04
    out={}
    for reps in (8,40):
        # Effect contrast y11-y10-y01+y00 = interaction; its standard error is 2 sigma/sqrt(reps).
        contrast=interaction+rng.normal(0,2*sigma/np.sqrt(reps),experiments)
        z=contrast/(2*sigma/np.sqrt(reps)); out[str(reps)]=float(np.mean(z>norm.ppf(.95)))
    return {"experiments":experiments,"interaction":interaction,"power_by_replicates":out}

def cusum_monitor():
    rng=np.random.default_rng(SEED+5); experiments=6000; length=200; k=.25; h=10.0
    def alarm_times(shifted):
        x=rng.normal(size=(experiments,length))
        if shifted: x[:,100:]+=0.5
        s=np.zeros(experiments); first=np.full(experiments,length+1)
        for t in range(length):
            s=np.maximum(0,s+x[:,t]-k); hit=(first==length+1)&(s>h); first[hit]=t+1
        return first
    null=alarm_times(False); alt=alarm_times(True)
    return {"experiments":experiments,"null_false_alarm":float(np.mean(null<=length)),"detected_within_50":float(np.mean((alt>100)&(alt<=150))),"threshold":h,"reference":k}

def lineage_guard():
    calibration={f"evt-{i:04d}" for i in range(100)}; evaluation={f"evt-{i:04d}" for i in range(93,193)}
    overlap=sorted(calibration&evaluation)
    raw_hashes={f"raw-{i:04d}" for i in range(100)}; transformed_hashes={f"scaled-{i:04d}" for i in range(93,193)}
    return {"stable_id_overlap":len(overlap),"overlap_ids":overlap,"raw_hash_overlap":len(raw_hashes&transformed_hashes),"reject":bool(overlap),"pipeline_hash_match":False}

def symmetric_coupling():
    sx=np.array([[0.,1.],[1.,0.]]); eye=np.eye(2); g=.3
    collective=g*(np.kron(sx,eye)+np.kron(eye,sx)); slot_odd=g*(np.kron(sx,eye)-np.kron(eye,sx))
    triplet=np.column_stack(([1,0,0,0],np.array([0,1,1,0])/np.sqrt(2),[0,0,0,1])); singlet=np.array([0,1,-1,0])/np.sqrt(2)
    spectrum=np.linalg.eigvalsh(triplet.T@collective@triplet)
    ordinary=g*(np.kron(sx,eye)+np.kron(eye,sx)); residual=np.linalg.norm(collective-ordinary)
    leakage=np.linalg.norm(singlet@slot_odd@triplet)
    return {"symmetric_spectrum":spectrum.tolist(),"ordinary_residual":float(residual),"slot_odd_singlet_leakage":float(leakage)}

def downgrade_gate():
    criteria={"exchange_symmetric_accessible_coupling":False,"positive_distance_from_complete_ordinary_family":False,"independent_calibration":True,"real_experimental_replication":False}
    operational_ready=all(criteria.values())
    return {"criteria":criteria,"operational_ready":operational_ready,"classification":"non_empirical_until_new_coupling" if not operational_ready else "testable"}

def run(): return {"systematic_mde":systematic_mde(),"paired_power":paired_power(),"ar1_sequential":ar1_sequential(),"profile_bootstrap_coverage":profile_bootstrap_coverage(),"negative_control_contamination":negative_control_contamination(),"replicated_factorial_power":replicated_factorial_power(),"cusum_monitor":cusum_monitor(),"lineage_guard":lineage_guard(),"symmetric_coupling":symmetric_coupling(),"downgrade_gate":downgrade_gate()}
if __name__=='__main__': print(json.dumps(run(),indent=2))
