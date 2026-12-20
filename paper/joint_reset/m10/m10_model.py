"""M10: absorption, thermalisation and re-emission. Synthetic finite-dimensional audit."""
import json, math, platform
from itertools import product
import numpy as np
SEED=160001
I=np.eye(2,dtype=complex)
Z=np.diag([1.,-1.]).astype(complex)

def td(a,b):
    return float(np.linalg.svd(a-b,compute_uv=False).sum()/2)

def gadrho(rho,gamma,p):
    if not (0<=gamma<=1 and 0<=p<=1): raise ValueError('domain')
    q=math.sqrt(1-gamma)
    ks=[math.sqrt(p)*np.array([[1,0],[0,q]],complex),
        math.sqrt(p)*np.array([[0,math.sqrt(gamma)],[0,0]],complex),
        math.sqrt(1-p)*np.array([[q,0],[0,1]],complex),
        math.sqrt(1-p)*np.array([[0,0],[math.sqrt(gamma),0]],complex)]
    return sum(k@rho@k.conj().T for k in ks)

def qstate(x):
    v=np.array([1.,0.],complex) if x==0 else np.array([0.,1.],complex)
    return np.outer(v,v.conj())

def q1_pure_loss(eta):
    # |0> -> |0,0>; |1> -> sqrt(eta)|1,0>+sqrt(1-eta)|0,1>
    if not 0<=eta<=1: raise ValueError('eta')
    s0=qstate(0); s1=eta*qstate(1)+(1-eta)*qstate(0)
    e0=qstate(0); e1=eta*qstate(0)+(1-eta)*qstate(1)
    return dict(eta=eta,system=td(s0,s1),environment=td(e0,e1),sum=td(s0,s1)+td(e0,e1))

def q2_thermal(gamma,p):
    o=[gadrho(qstate(x),gamma,p) for x in (0,1)]
    tau=np.diag([p,1-p]).astype(complex)
    return dict(gamma=gamma,p=p,dist=td(o[0],o[1]),to_tau=[td(x,tau) for x in o],outputs=[x.real.tolist() for x in o])

def q3_fixed_point(gamma,p):
    tau=np.diag([p,1-p]).astype(complex)
    return dict(gamma=gamma,p=p,dist=td(gadrho(tau,gamma,p),tau),tau=tau.real.tolist())

def q4_markov_decay(gamma,p,times):
    rows=[]
    for t in times:
        g=1-math.exp(-gamma*t)
        rows.append(dict(t=t,dist=q2_thermal(g,p)['dist'],expected=math.exp(-gamma*t)))
    return rows

def q5_reemit_after_reset(gamma,p,eta):
    # complete reset to tau, followed by ordinary loss/re-emission does not restore input
    tau=np.diag([p,1-p]).astype(complex)
    out0=gadrho(qstate(0),1.,p); out1=gadrho(qstate(1),1.,p)
    # an ordinary amplitude-loss stage acting after reset
    return dict(eta=eta,p=p,after_reset=td(out0,out1),before_reset=q1_pure_loss(eta)['system'])

def q6_detailed_balance(p):
    if not 0<p<1: raise ValueError('p')
    return dict(p=p,ratio=(1-p)/p,log_ratio=math.log((1-p)/p))

def q7_landauer(p,T=300.):
    if not 0<p<1 or T<=0: raise ValueError('domain')
    H=-(p*math.log(p)+(1-p)*math.log(1-p))
    kB=1.380649e-23
    return dict(p=p,T=T,entropy_nats=H,heat_lower_bound=kB*T*H)

def mutual_binary(m,err):
    if not (m>=1 and 0<=err<=.5): raise ValueError('domain')
    # X uniform, m independent binary fragments with flip probability err
    joint={}
    for x in (0,1):
        for ys in product((0,1),repeat=m):
            prob=.5
            for y in ys: prob*=((1-err) if y==x else err)
            joint[(x,ys)]=prob
    py={ys:sum(joint[(x,ys)] for x in (0,1)) for ys in product((0,1),repeat=m)}
    Ixy=0.
    for (x,ys),v in joint.items():
        if v: Ixy+=v*math.log(v/(.5*py[ys]))
    return Ixy/math.log(2)

def q8_redundancy(err,max_m=8):
    vals=[dict(m=m,mutual_bits=mutual_binary(m,err)) for m in range(1,max_m+1)]
    return dict(err=err,rows=vals)

def q9_petz_classical(err):
    if not 0<=err<=.5: raise ValueError('err')
    # Binary symmetric channel. The exact Bayes/Petz recovery is the posterior and has accuracy 1-err.
    return dict(err=err,forward_tv=1-2*err,recovered_accuracy=1-err,coherent_phase_not_accessed=True)

def q10_drift_counterexample(rng,n=20000):
    # Ordinary detector memory: a smooth flip-rate drift can mimic persistence
    # if the input label is held fixed. Randomizing the input makes the same drift visible
    # only in calibration blocks, not as a source-specific identity signal.
    p=.15
    fixed=np.zeros(n,int); z_fixed=np.empty(n,int); z_rand=np.empty(n,int)
    x=rng.integers(0,2,n)
    for i in range(n):
        p=float(np.clip(.15+.12*math.sin(2*math.pi*i/1600)+.005*rng.normal(),.005,.35))
        z_fixed[i]=0 if rng.random()>p else 1
        z_rand[i]=x[i] if rng.random()>p else 1-x[i]
    bf=z_fixed.reshape(100,-1).mean(axis=1)
    br=z_rand.reshape(100,-1).mean(axis=1)
    return dict(n=n,fixed_mean=float(z_fixed.mean()),randomized_mean=float(z_rand.mean()),
                fixed_block_autocorrelation=float(np.corrcoef(bf[:-1],bf[1:])[0,1]),
                randomized_block_autocorrelation=float(np.corrcoef(br[:-1],br[1:])[0,1]))

def run():
    rng=np.random.default_rng(SEED)
    return dict(seed=SEED,versions=[platform.python_version(),np.__version__],
        q1=[q1_pure_loss(x) for x in (.0,.1,.3,.5,.8,1.)],
        q2=[q2_thermal(g,p) for g,p in ((.2,.5),(.5,.2),(.9,.8),(1.,.3))],
        q3=[q3_fixed_point(g,p) for g,p in ((.2,.2),(.5,.7),(1.,.3))],
        q4=q4_markov_decay(.8,.3,[0,.25,.5,1,2,4]),
        q5=[q5_reemit_after_reset(g,p,e) for g,p,e in ((.2,.3,.8),(.9,.7,.2))],
        q6=[q6_detailed_balance(p) for p in (.1,.3,.5,.8,.9)],
        q7=[q7_landauer(p) for p in (.01,.1,.5,.9,.99)],
        q8=[q8_redundancy(e) for e in (.0,.05,.2,.4)],
        q9=[q9_petz_classical(e) for e in (.0,.1,.3,.49)],
        q10=q10_drift_counterexample(rng))
if __name__=='__main__': print(json.dumps(run(),indent=2,allow_nan=False))
