"""v12.22-v12.31 reopening-condition audit; mathematical/synthetic evidence only."""
from __future__ import annotations
import hashlib,json,math
import numpy as np
from scipy.optimize import nnls
from scipy.stats import norm

SEED=122231

def gauge_audit():
    x=np.linspace(0,1,1001); a=.2*np.sin(2*np.pi*x); chi=.3*x
    shifted=a+np.gradient(chi,x)
    bare_change=float(np.trapezoid(shifted-a,x)); endpoint=float(chi[-1]-chi[0])
    compensated=float(np.trapezoid(shifted,x)-endpoint-np.trapezoid(a,x))
    return {"bare_open_path_change":bare_change,"endpoint_phase":endpoint,"compensated_residual":compensated}

def no_signalling_audit():
    bell=np.array([1,0,0,1],complex)/np.sqrt(2); rho=np.outer(bell,bell.conj()); p=.35
    k0=np.array([[1,0],[0,np.sqrt(1-p)]]); k1=np.array([[0,np.sqrt(p)],[0,0]])
    out=sum(np.kron(k,np.eye(2))@rho@np.kron(k,np.eye(2)).conj().T for k in (k0,k1))
    ptr=lambda r: np.trace(r.reshape(2,2,2,2),axis1=0,axis2=2)
    unconditional=.5*np.sum(abs(np.linalg.eigvalsh(ptr(out)-ptr(rho))))
    selected=np.kron(k0,np.eye(2))@rho@np.kron(k0,np.eye(2)).conj().T; selected/=np.trace(selected)
    conditional=.5*np.sum(abs(np.linalg.eigvalsh(ptr(selected)-ptr(rho))))
    return {"unconditional_trace_distance":float(unconditional),"postselected_trace_distance":float(conditional),"damping":p}

def excitation_swap():
    # One-excitation basis |photon-in>, |atom>, |photon-out>; two resonant pi/2 rotations.
    swap=np.array([[0,-1j,0],[-1j,0,0],[0,0,1]],complex); read=np.array([[1,0,0],[0,0,-1j],[0,-1j,0]],complex)
    initial=np.array([1,0,0],complex); middle=swap@initial; final=read@middle
    number=np.eye(3); conservation=max(abs(initial.conj()@number@initial-middle.conj()@number@middle),abs(middle.conj()@number@middle-final.conj()@number@final))
    return {"middle_populations":(abs(middle)**2).tolist(),"final_populations":(abs(final)**2).tolist(),"number_error":float(conservation),"ordinary_swap_fidelity":float(abs(final[2])**2)}

def partial_distinguishability():
    gammas=np.array([0.,.25,.5,.75,1.]); standard=(1-gammas**2)/2
    identity_label=(1-abs(gammas)**2)/2
    return {"overlaps":gammas.tolist(),"coincidences":standard.tolist(),"max_identity_residual":float(np.max(abs(standard-identity_label)))}

def memory_equivalence():
    # Static hidden bit z and a putative persistent identity bit produce the same controlled histories.
    controls=[(0,0),(0,1),(1,0),(1,1)]; pz=.63; static=[]; identity=[]
    for u1,u2 in controls:
        prob=pz*int((1^u1^u2)==1)+(1-pz)*int((0^u1^u2)==1)
        static.append(prob); identity.append(prob)
    return {"controls":[list(x) for x in controls],"static_memory":static,"identity_memory":identity,"max_difference":float(np.max(abs(np.array(static)-identity)))}

def convex_ordinary_fit():
    atoms=np.array([[.8,.1,.1],[.2,.7,.1],[.1,.2,.7]]).T; true_w=np.array([.2,.35,.45]); candidate=atoms@true_w
    # Add normalization as an exact row and solve nonnegative least squares.
    w,_=nnls(np.vstack([atoms,np.ones(3)]),np.r_[candidate,1.]); fit=atoms@w
    return {"candidate":candidate.tolist(),"weights":w.tolist(),"residual":float(np.linalg.norm(fit-candidate)),"weight_sum":float(w.sum())}

def calibration_support():
    nominal=.04; radius=.05; large=.08
    return {"nominal_distance":nominal,"uncertainty_radius":radius,"robust_lower":max(0.,nominal-radius),"large_signal_lower":max(0.,large-radius)}

def realistic_power():
    rng=np.random.default_rng(SEED); experiments=12000; blocks=80; effect=.025; sigma=.07; retention=.9
    keep=rng.random((experiments,blocks))<retention; diff=effect+rng.normal(0,sigma,(experiments,blocks)); n=keep.sum(1)
    means=(diff*keep).sum(1)/n; centered=(diff-means[:,None])*keep; se=np.sqrt((centered**2).sum(1)/(n-1)/n)
    power=float(np.mean(means/se>norm.ppf(.95)))
    systematic=.02; robust_power=float(np.mean((means-systematic)/se>norm.ppf(.95)))
    return {"experiments":experiments,"blocks":blocks,"retention":retention,"nominal_power":power,"systematic_robust_power":robust_power,"mean_retained":float(n.mean())}

def preregistration_guard():
    required=("hypothesis","ordinary_family","calibration_hash","stopping_rule","seed","observable")
    plan={k:v for k,v in zip(required,("H1","complete-v1","abc123","fixed-80",122231,"contrast"))}
    canonical=json.dumps(plan,sort_keys=True,separators=(',',':')).encode(); digest=hashlib.sha256(canonical).hexdigest()
    mutated=dict(plan,stopping_rule="optional"); changed=hashlib.sha256(json.dumps(mutated,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    incomplete={k:v for k,v in plan.items() if k!='ordinary_family'}
    return {"complete_valid":all(k in plan for k in required),"incomplete_valid":all(k in incomplete for k in required),"digest":digest,"mutation_detected":digest!=changed}

def reopen_decision():
    gates={"consistent_coupling":False,"ordinary_family_separation":False,"independent_calibration":True,"adequate_power":False,"real_replication":False}
    return {"gates":gates,"reopen":all(gates.values()),"recommendation":"pause_identity_claims_continue_methods_only"}

def run():
    return {"gauge_audit":gauge_audit(),"no_signalling_audit":no_signalling_audit(),"excitation_swap":excitation_swap(),"partial_distinguishability":partial_distinguishability(),"memory_equivalence":memory_equivalence(),"convex_ordinary_fit":convex_ordinary_fit(),"calibration_support":calibration_support(),"realistic_power":realistic_power(),"preregistration_guard":preregistration_guard(),"reopen_decision":reopen_decision()}
if __name__=='__main__': print(json.dumps(run(),indent=2))
