"""Public summary audit and synthetic stress tests. No event records are inferred."""
import json
from pathlib import Path
import math
import platform
import numpy as np
import scipy

SEED = 150701
ROOT = Path(__file__).resolve().parent
H,V = np.eye(2)
D,A = (H+V)/np.sqrt(2), (H-V)/np.sqrt(2)
outer = lambda a,b: np.outer(a,b.conj())
kron = np.kron
PHI = (kron(H,H)+kron(V,V))/np.sqrt(2)


def read():
    return json.loads((ROOT/'published.json').read_text())


def reader(q,p):
    if not (0 <= q <= 1 and .5 <= p <= 1):
        raise ValueError("domain")
    return 1-q+2*q*math.sqrt(p*(1-p))


def time_bins(ordinary_overlap):
    """Direct coherent alternatives for a plus and minus time-bin product.
    No identity tag. The time input states alone are perfectly distinguishable.
    """
    if not 0 <= ordinary_overlap <= 1:
        raise ValueError("domain")
    u = kron(D,H)
    v = kron(A,math.sqrt(ordinary_overlap)*H+math.sqrt(1-ordinary_overlap)*V)
    direct = np.outer(u,v)
    swap = direct.T
    m = np.arange(4)//2
    same = m[:,None] == m[None,:]
    reference = (abs(direct)**2+abs(swap)**2)/4
    signal = abs(direct-swap)**2/4
    return dict(ordered_input_overlap=float(abs(u@v)**2),
                ratios=[float(signal[k].sum()/reference[k].sum()) for k in (same,~same)],
                integrated=float(signal.sum()/reference.sum()))


def required_gamma(low,high,c):
    if low<=0 or high<low or not 0<=c<=1:
        raise ValueError("domain")
    return high/low*(1-c)/(1+c)


def floor_tag(low,high,gamma):
    if low<=0 or high<low or gamma<1:
        raise ValueError("domain")
    return max(0.,(high-gamma*low)/(high+gamma*low))


def route(a,b,z):
    """Two optical routings after tracing a spectator tag."""
    return outer(a,a)+outer(b,b)+z*outer(a,b)+np.conj(z)*outer(b,a)


def bell(rho):
    return float((PHI@rho@PHI).real)


def geometry(c,k=0.):
    if not 0<=c<=1 or not 0<=k<=1:
        raise ValueError("domain")
    if c==1:
        return 1.
    return .5+.5*c*(1-k)/(1-c*k)


def odds_cap(c,f0):
    if not 0<=c<=1 or not 0<=f0<=1:
        raise ValueError("domain")
    if c==1:
        return float(f0>0)
    return (1+c)*f0/(1-c+2*c*f0)


def need_reference(c,f):
    if not 0<=c<1 or not 0<=f<=1:
        raise ValueError("domain")
    return (1-c)*f/(1+c-2*c*f)


def calibrated(c,f0,kmax):
    if not (0<=c<=1 and 0<=f0<=1 and 0<=kmax<=1):
        raise ValueError("domain")
    return 1. if c*kmax==1 else min(1.,(1+c)*f0/(1-c*kmax))


def ideal(tag):
    # DH -> transmitted D,H and reflected -V,A (common amplitude 1/3).
    x,y = kron(D,H)/3,-kron(V,A)/3
    rho = route(x,y,tag)
    j = bell(rho)
    p = float(np.trace(rho))
    return dict(success=p,joint=j,fidelity=j/p)


def tagged(a,b,z):
    """Explicit order-tag environment, complex overlap <tag_B|tag_A>=z."""
    v = np.conj(z)*H+math.sqrt(max(0.,1-abs(z)**2))*V
    amp = np.outer(a,H)+np.outer(b,v)
    return amp@amp.conj().T


def random_audit(rng,n=5000):
    def unit(size):
        v = rng.normal(size=size)+1j*rng.normal(size=size)
        return v/np.linalg.norm(v)
    err,slack,failure = 0.,[1.]*5,0
    for _ in range(n):
        a,b,c,d = [unit(2) for j in range(4)]
        u = abs(np.vdot(a,c))*abs(np.vdot(b,d))
        x,y = rng.uniform(.001,.3,2)
        r,t = x*kron(a,b),y*kron(c,d)
        z = rng.random()*np.exp(2j*np.pi*rng.random())
        rho = tagged(r,t,z)
        err = max(err,float(np.max(abs(rho-route(r,t,z)))))
        p = np.trace(rho).real
        j,j0 = bell(rho),bell(route(r,t,0.))
        f = j/p
        diff = [geometry(abs(z),u)-f, calibrated(abs(z),j0/(x*x+y*y),u)-f,
                (1+abs(z))*j0-j, j-(1-abs(z))*j0, odds_cap(abs(z),j0/(x*x+y*y))-f]
        slack = [float(min(a,b)) for a,b in zip(slack,diff)]
        failure += int(min(diff)<-1.e-12)
    return dict(samples=n,max_matrix_error=err,minimum_slack=slack,violations=failure)


def naive_fake(f):
    """A separable, setting-dependent loss model for three Pauli bases.
    A shared classical axis j and sign select product polarizations.
    Local efficiency is 1 along j and d on either mismatched axis.
    """
    if not .5<=f<=1:
        raise ValueError('target')
    v = (4*f-1)/3
    d = math.sqrt((1/v-1)/2)
    laws = np.zeros((3,3,2,2))
    plus = np.array([1.,-1.])
    for j,sign in enumerate([1,-1,1]):
        for s in (-1,1):
            for x in range(3):
                for y in range(3):
                    a = (1+s*plus)/2 if j==x else np.full(2,d/2)
                    b = (1+sign*s*plus)/2 if j==y else np.full(2,d/2)
                    laws[x,y] += np.outer(a,b)/6
    accepted = laws.sum((2,3))
    cond = laws/accepted[:,:,None,None]
    corr = np.einsum('xyij,i,j->xy',cond,plus,plus)
    expected = np.eye(3)*[v,-v,v]
    target = (1+expected[:,:,None,None]*np.outer(plus,plus))/4
    return dict(relative_detection=d,actual_input_fidelity=.5,
                reconstructed=float((1+np.trace(corr@np.diag([1,-1,1])))/4),
                coincidence_equal=float(accepted[0,0]),coincidence_unequal=float(accepted[0,1]),
                max_probability_error=float(np.max(abs(cond-target))))


def test_plan(rng,c=.68,n=4000000,reps=20000,delta=.0002,bet=.009,eta=.09):
    """Fixed-endpoint illustrative plan. eta common two-photon collection.
    Fair route selection, uniform Pauli setting. Scores include zeros.
    """
    if not 0<=delta<=1 or not 0<bet<1/(2*(1+c)+delta):
        raise ValueError('bet')
    scores = np.array([2.,-1.,-2*(1+c),1+c,0.])
    logs = np.log1p(bet*(scores-delta))
    output=[]
    for tag in (c,.90):
        p=[]
        for v in (tag,0.):
            obs=ideal(v)
            good=(1+2*obs['fidelity'])/3
            total=eta*obs['success']/2
            p.extend([total*good,total*(1-good)])
        p.append(1-sum(p))
        k=rng.multinomial(n,p,size=reps)
        num=int(np.sum(k@logs>math.log(200)))
        output.append(dict(tag=tag,probabilities=p,mean=float(scores@p),
                           log_mean=float(n*(logs@p)),rejected=num,
                           mc_plugin_se=math.sqrt(num/reps*(1-num/reps)/reps)))
    return dict(n=n,reps=reps,delta=delta,bet=bet,collection=eta,c=c,
                scores=scores.tolist(),threshold=math.log(200),cases=output)


def run():
    raw=read()
    su=raw['su']
    low,high=su['same'],su['different']
    f=raw['nakav']['fidelities']
    c=reader(.8,.9)
    rng=np.random.default_rng(SEED)
    def grid(t):
        return dict(c=t,needed_gamma=required_gamma(low,high,t),
                    gain_same=low/(1-t),gain_different=high/(1+t),
                    free_geometry=geometry(t),cap_if_reference_point30=odds_cap(t,.30),minimum_k_point4=geometry(t,.4),
                    calibrated_example=calibrated(t,.27,.55),ideal=ideal(t))
    return dict(seed=SEED,versions=[platform.python_version(),np.__version__,scipy.__version__],
                public_summary_inputs=raw,models=[grid(t) for t in (0,c,reader(1,.6)**14)],
                su=dict(ratio=high/low,perfect_order_counterexample=time_bins(.70),
                        floor_by_gamma={str(g):floor_tag(low,high,g) for g in [1,1.05,1.08,1.2,6]},
                        stress_only={str(e):required_gamma(low+e,high-e,c) for e in [0,.005,.01,.02]}),
                gate=dict(free_floor=[2*x-1 for x in f],
                          ideal_floor=[(4*x-1)/(1+2*x) for x in f],
                          perfect_tag_margin=min(f)-.5,
                          required_reference_floor=[need_reference(c,x) for x in f],
                          stress_margin=min(f)-.02-(.9*odds_cap(c,.30)+.1),
                          odds_cap_reference_point27=odds_cap(c,.27),
                          synthetic_spam=[naive_fake(x) for x in f],
                          contamination_at_min_if_bias_point02=(min(f)-.02-.5)/.5,
                          ideal_at_visibility=ideal(raw['nakav']['visibility'])),
                passive_check=random_audit(rng),synthetic_design=test_plan(rng),
                inefficient_pilot=test_plan(rng,n=2000000,bet=.08),
                alternative_n=test_plan(rng,n=2000000))


if __name__=='__main__':
    print(json.dumps(run(),ensure_ascii=False,indent=2,allow_nan=False))
