"""Conditional exclusion of a transported source tag. No raw apparatus data."""
from itertools import product
from math import sqrt, sin, cos, pi, log, ceil
import json
import platform

import numpy as np
import scipy
from scipy.linalg import expm
import cvxpy as cp
import clarabel

SEED, REPS = 150601, 20000
A_TEST, DELTA = .005, .0005
RATE, ACC = .80, .90
X = np.array([[0,1],[1,0]],complex)
Y = np.array([[0,-1j],[1j,0]])
Z = np.diag([1.,-1.])
I = np.eye(2)


def ceiling(q,p):
    """Maximum positive swap expectation at response >=q, accuracy >=p."""
    if not (0<=q<=1 and .5<=p<=1):
        raise ValueError('invalid response or accuracy')
    return 1-q+2*q*sqrt(p*(1-p))


def max_accuracy(s,q):
    if not (0<q<=1 and abs(s)<=1):
        raise ValueError('invalid overlap or response')
    z=max(0.,(abs(s)+q-1)/q)
    return (1+sqrt(max(0.,1-z*z)))/2


def swap(d):
    return np.eye(d*d).reshape(d,d,d,d).transpose(1,0,2,3).reshape(d*d,d*d)


def pure_input(s):
    return np.kron([1.,0.],[sqrt(s),sqrt(1-s)])


def optimal_reader(s,q):
    """Independent POVM optimization, full ordered two-qubit space."""
    u=pure_input(s)
    v=swap(2)@u
    a,b=np.outer(u,u),np.outer(v,v)
    m,n=cp.Variable((4,4),symmetric=True),cp.Variable((4,4),symmetric=True)
    con=[m>>0,n>>0,np.eye(4)-m-n>>0,cp.trace((a+b)@(m+n))==2*q]
    obj=cp.trace(a@m+b@n)/2
    prob=cp.Problem(cp.Maximize(obj),con)
    prob.solve(solver='CLARABEL',tol_gap_abs=1e-9,tol_gap_rel=1e-9,tol_feas=1e-9)
    if prob.status!='optimal':
        raise RuntimeError(prob.status)
    return dict(s=s,q=q,analytic=max_accuracy(s,q),sdp=float(prob.value/q),
                error=abs(max_accuracy(s,q)-float(prob.value/q)),
                violation=max(float(np.max(c.violation())) for c in con))


def occupations(d,T):
    """Ordered one-per-port input to normalized output Fock occupations."""
    # a_k -> sqrt(T)c_k + i sqrt(1-T)d_k, b_k -> i sqrt(1-T)c_k + sqrt(T)d_k
    U=np.kron(np.array([[sqrt(T),1j*sqrt(1-T)],[1j*sqrt(1-T),sqrt(T)]]),np.eye(d))
    out=[(i,j) for i in range(2*d) for j in range(i,2*d)]
    W=np.array([[(U[i,k]*U[j,d+l]+U[j,k]*U[i,d+l])/sqrt(1+(i==j))
                 for k,l in product(range(d),repeat=2)] for i,j in out])
    return W,np.array([i<d<=j for i,j in out])


def gaussian(rng,shape):
    return rng.normal(size=shape)+1j*rng.normal(size=shape)


def check_mixed(rng,repeats=300):
    """Entangled environment, mixed preparations, arbitrary joint three-outcome POVMs."""
    fs=np.kron(swap(2),I)
    err,unit,slack=[],[],[]
    for _ in range(repeats):
        g=gaussian(rng,(8,3))
        rho=g@g.conj().T/np.vdot(g,g).real
        s=np.trace(fs@rho).real
        T=rng.uniform(.1,.9)
        w,coin=occupations(2,T)
        unit.append(np.max(abs(w.conj().T@w-np.eye(4))))
        k=np.kron(w[coin],I)
        pc=np.trace(k@rho@k.conj().T).real
        err.append(abs(pc-(T*T+(1-T)**2-2*T*(1-T)*s)))
        iso=np.linalg.qr(gaussian(rng,(24,8)))[0]
        effects=[t.conj().T@t for t in np.split(iso,3)]
        p=np.array([[np.trace(e@r).real for e in effects] for r in (rho,fs@rho@fs)])
        good=(p[0,0]+p[1,1])/2
        wrong=(p[0,1]+p[1,0])/2
        slack.append(p[:,2].mean()+2*sqrt(good*wrong)-abs(s))
    return dict(samples=repeats,fock_error=float(max(err)),isometry_error=float(max(unit)),
                minimum_slack=float(min(slack)))


def storage(angle):
    """One excitation in degenerate doublets, external label unchanged."""
    # basis: [photon 0, photon 1, material 0, material 1] tensor source register
    transfer=np.kron(np.kron(X,I),I)
    mark=np.kron(np.kron(np.diag([0.,1.]),Y),np.diag([0.,1.]))
    charge=np.kron(np.eye(4),Z)
    write=expm(-1j*pi*transfer/2)
    codes=[]
    storage_error=[]
    for j in (0,1):
        start=np.kron([1.,0.,0.,0.],I[j])
        stored=write@start
        end=write.conj().T@expm(-1j*angle*mark)@stored
        storage_error.extend([np.linalg.norm(stored[:4]),np.linalg.norm(end[4:]),
                              np.linalg.norm(end.reshape(4,2)[:,1-j])])
        codes.append(end.reshape(4,2)[:2,j])
    pair=np.kron(*codes)
    s=float(np.vdot(pair,swap(2)@pair).real)
    return dict(angle=angle,swap=s,coincidence=(1-s)/2,accuracy=max_accuracy(s,1.),
                error=float(max(storage_error)),
                commutator=float(max(np.linalg.norm(g@charge-charge@g) for g in (mark,transfer))))


def adaptive(theta,steps=6):
    """Full branch laws. A persistent label versus an ordinary static detuning.
    Independent bit priors, conditional controls, dephasing and readout confusion.
    """
    joint0=np.kron(np.ones((2,2))/2,np.ones((2,2))/2)
    branches={'':(joint0,[np.ones((2,2))/4 for _ in (0,1)])}
    worst=0.
    for k in range(steps):
        nxt={}
        for key,(rho,parts) in branches.items():
            a=.16*k+(.4 if key.endswith('1') else -.1)
            ctrl=expm(-1j*a*X)
            joint=expm(-1j*theta*np.kron(Z,Z))@np.kron(ctrl,I)
            tmp=joint@rho@joint.conj().T
            mats=[]
            for j,part in enumerate(parts):
                u=expm(-1j*(-1)**j*theta*Z)@ctrl
                mats.append(u@part@u.conj().T)
            for reported in (0,1):
                rr=np.zeros_like(rho,complex)
                mm=[np.zeros((2,2),complex) for j in range(2)]
                for true in (0,1):
                    v=np.array([1,1j*(-1)**true])/sqrt(2)
                    proj=np.outer(v,v.conj())
                    w=.97 if true==reported else .03
                    for flip,p in [(I,.98),(Z,.02)]:
                        op=proj@flip
                        big=np.kron(op,I)
                        rr+=p*w*big@tmp@big.conj().T
                        for j in (0,1):
                            mm[j]+=p*w*op@mats[j]@op.conj().T
                worst=max(worst,float(np.max(abs(np.trace(rr.reshape(2,2,2,2),
                                                    axis1=1,axis2=3)-sum(mm)))))
                nxt[key+str(reported)]=(rr,mm)
        branches=nxt
    return np.array([np.trace(r).real for r,_ in branches.values()]),worst


def radius(n,c,alpha=A_TEST):
    return (4-2*c)*sqrt(log(1/alpha)/(2*n))


BET=.06
N_PRIMARY=500000


def log_factors(delta,c=ceiling(RATE,ACC),bet=BET):
    if not 0<=delta<=1 or not 0<=c<=1 or not 0<bet<1/(2+delta):
        raise ValueError('domain')
    return np.log1p(bet*(np.array([2*(1-c),-2.,0.])-delta))


def exact_tail(n,pr,pt,delta):
    """IID planning only. Sum over reference counts, including uncertainty for numerical ties."""
    from scipy.stats import binom
    if pr<=0 or pt<=0 or max(pr,pt)>1:
        raise ValueError('domain')
    r=pr/2
    t=(pt/2)/(1-r)
    z=log_factors(delta)
    lo=int(binom.ppf(1e-14,n,r))
    hi=int(binom.isf(1e-14,n,r))
    a=np.arange(lo,hi+1)
    mass=binom.pmf(a,n,r)
    missing=binom.cdf(lo-1,n,r)+binom.sf(hi,n,r)
    cut=(n*z[2]+a*(z[0]-z[2])-log(1/A_TEST))/(z[2]-z[1])
    small=float(mass@binom.cdf(np.ceil(cut-1e-7)-1,n-a,t))
    large=float(mass@binom.cdf(np.ceil(cut+1e-7)-1,n-a,t)+missing)
    return dict(probability=small,upper_with_tail=min(1.,large),
                omitted=float(missing),normalization_error=float(abs(mass.sum()+missing-1)))


def memory_stress(rng,n=N_PRIMARY):
    """Successive blocks inherit a detector state. Within each, gates are randomized."""
    totals=np.zeros((REPS,3),dtype=np.int64)
    previous=np.zeros(REPS,dtype=bool)
    c=ceiling(RATE,ACC)
    for _ in range(20):
        block=np.empty_like(totals)
        for state in (False,True):
            pr=.016 if not state else .024
            pt=(1-c)*pr-DELTA
            mask=previous==state
            block[mask]=rng.multinomial(n//20,[pr/2,pt/2,1-(pr+pt)/2],int(mask.sum()))
        totals+=block
        previous=block[:,0]>250
    return dict(n=n,rejected=int((totals@log_factors(DELTA)>log(1/A_TEST)).sum()),
                mean_reference_clicks=float(totals[:,0].mean()))


def selective_loss():
    # A permanently distinguishable and a fully overlapping sector.
    # A pre-routing survival flag passes only the overlapping sector.
    h=.25
    return dict(pass_probability=h,pre_swap=h,passed_swap=1.,failed_swap=0.,
                pre_perfect_response=1-h,passed_perfect_response=0.,
                pre_forced=(1-h)+h/2,passed_forced=.5)


def test_design(rng,n,pr,pt,delta=DELTA):
    """Fresh independent fair route. Counts include misses. Synthetic only."""
    c=ceiling(RATE,ACC)
    k=rng.multinomial(n,[pr/2,pt/2,1-(pr+pt)/2],size=REPS)
    z=2*((1-c)*k[:,0]-k[:,1])/n
    exp=(1-c)*pr-pt
    threshold=delta+radius(n,c)
    return dict(n=n,reference=pr,test=pt,delta=delta,expected_score=exp,
                critical_strict=threshold,mean=float(z.mean()),sd=float(z.std(ddof=1)),
                hoeffding_rejected=int((z>threshold).sum()),
                betting_rejected=int((k@log_factors(delta)>log(1/A_TEST)).sum()),
                iid_betting=exact_tail(n,pr,pt,delta))


def overlap(a,b):
    return float(np.sqrt(np.array(a)*np.array(b)).sum())


def repeated():
    # Realize q=1 with product optical degrees of freedom and a joint
    # symmetric/antisymmetric measurement of the two inputs per degree.
    p=.60
    f=ceiling(1.,p)
    u=pure_input(f)
    v=swap(2)@u
    sym=(u+v)/np.linalg.norm(u+v)
    anti=(u-v)/np.linalg.norm(u-v)
    basis=np.stack([(sym+anti)/sqrt(2),(sym-anti)/sqrt(2)])
    a,b=(basis@u)**2,(basis@v)**2
    # 14 independent internal degrees vs copying one random guess 14 times.
    # Group by number of zero outcomes instead of materializing a 4**14 state.
    from scipy.stats import binom
    k=np.arange(15)
    fresh=overlap(binom.pmf(k,14,a[0]),binom.pmf(k,14,b[0]))
    tied=overlap(a,b)
    # If advantage decays as .1/j, the limiting product comes from Euler's sine product.
    slow=float(np.prod([ceiling(1.,.5+.1/j) for j in range(1,10001)]))
    return dict(accuracy=float(a[0]),reverse_accuracy=float(b[1]),
                fresh=fresh,tied=tied,analytic_14=f**14,
                product_10000=slow,limit=sqrt(sin(pi/5)/(pi/5)),
                first_incompatible_at_076={str(v):int(log(.76)/log(ceiling(1.,v)))+1
                                           for v in [.51,.55,.60,.70,.80,.90]})


def direct_witness():
    # A reader answers with certainty from separate orthogonal source codes.
    # Once codes are moved to an external register, order information can vanish.
    a,b=np.array([1.,0.]),np.array([0.,1.])
    ext=np.kron(a,b)
    def expectation(k,operator):
        return float(np.vdot(k,operator@k).real)
    return dict(carried=expectation(np.kron(a,b),swap(2)),
                external=expectation(np.kron(np.kron(a,a),ext),np.kron(swap(2),np.eye(4))),
                selector_apparent_visibility=1-.0048/.02)


def calibrated_alias():
    """Two IID worlds with identical R/T records, even with arbitrarily many gates.
    World A: matched reference, no extra loss, bare polarization mismatch.
    World B: 14 readable product codes and one outcome-independent transmission
    factor on the T route only (before detection). Includes all no-click gates.
    """
    pr,pt=.02,.0048
    def rates(s,transmission):
        # Pair and common throughput 2*pr. R coin 1/2. T coin (1-s)/2.
        t=2*pr*.5*(1-s)*transmission
        return [.5*pr,.5*(1-pr),.5*t,.5*(1-t)]
    out=[]
    for name,c in [('perfect_or_unlimited',0.),('answer80_correct90',ceiling(RATE,ACC)),
                   ('fourteen_at_60',ceiling(1.,.6)**14)]:
        ideal=pr*(1-c)
        trans=pt/ideal
        d=ideal-pt
        out.append(dict(name=name,c=c,ideal_test_rate=ideal,
                        required_signed_bias=d,test_transmission=trans,
                        null_law=rates(c,trans)))
    return dict(order=['R1','R0','T1','T0'],matched_swap=1-pt/pr,
                matched_law=rates(1-pt/pr,1.),candidates=out)


def run():
    rng=np.random.default_rng(SEED)
    null,_=adaptive(0.)
    paths=[]
    for angle in [0.,.001,.01,.10,.40]:
        p,err=adaptive(angle)
        paths.append(dict(angle=angle,tv=float(abs(p-null).sum()/2),
                          norm_error=float(abs(1-p.sum())),ordinary_refit=err,
                          upper=min(1,6*angle)))
    c=ceiling(RATE,ACC)
    pr=.02
    pt=.0048
    designs=[test_design(rng,n,pr,pt) for n in (100000,N_PRIMARY,10**7,3*10**7)]
    edge=test_design(rng,N_PRIMARY,pr,(1-c)*pr-DELTA)
    valid_fake=test_design(rng,N_PRIMARY,pr,pt,pr-pt)
    return dict(seed=SEED,repetitions=REPS,repeat=repeated(),placement=direct_witness(),
                environment=[platform.python_version(),np.__version__,scipy.__version__,cp.__version__,clarabel.__version__],
                storage=[storage(x) for x in (0.,.001,.1,pi/4,pi/2)],
                adaptive=paths,mixed=check_mixed(rng),
                povm=[optimal_reader(s,q) for s in (.25,.76,.95) for q in (.2,.8,1.)],
                sensitivity=[dict(s=s,forced=max_accuracy(s,1),accuracy_at_80pct=max_accuracy(s,.8),
                                  unambiguous=1-s,max_perfect_all_if_h_point25=1-.25*s)
                             for s in (.60,.68,.70,.72,.74,.76,.78,.88)],
                selection=selective_loss(),bias_alias=calibrated_alias(),
                design=dict(bet=BET,n_primary=N_PRIMARY,coverage=RATE,accuracy=ACC,ceiling=c,alpha=A_TEST,synthetic=designs,
                            null_edge=edge,memory_null=memory_stress(rng),fully_selective_loss=valid_fake,
                            n_power90_sufficient=ceil((4-2*c)**2*(sqrt(log(1/A_TEST))+sqrt(log(10)))**2/
                                                     (2*((1-c)*pr-pt-DELTA)**2))))


if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))
