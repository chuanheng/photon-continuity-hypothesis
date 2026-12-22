"""M18. Audit a fixed-length ordered stream, including explicit missing slots."""
import json
import numpy as np
from math import log, sqrt

seed = 221800
tau = np.sqrt([1.2,.8,1.])
G = np.array([[1,-.5,0],[0,1.5,0],[0,0,1.]])
D = np.array([[1,1/3,0],[0,2/3,0],[0,0,1.]])
w = np.stack([tau@G,(1/tau)@G])
# index order X+, X-, Z0C, Z0E, Z0N, Z1C, Z1E, Z1N
score = np.r_[0.,-2.,1-w.ravel()]
alpha = .008
stake = .04
tv = .00015
I = np.eye(2)
X = np.array([[0.,1],[1,0]])
Z = np.diag([1.,-1])

def operator(p,t):
    return p*(X-I)+(1-p)*(I-np.diag([t,1/t]))

def best(p):
    # explicit maximizing standard instrument: sector j and control eigenstate
    if not 0<=p<=1:
        raise ValueError("p")
    val,idx,vec = -np.inf,None,None
    for j,t in enumerate(tau):
        a,U = np.linalg.eigh(operator(p,t))
        if a[-1]>val:
            val,idx,vec = float(a[-1]),j,U[:,-1]
    return val,idx,vec

def probs(p,j,v):
    a = (v@X@v).real
    return np.r_[p*np.array([1+a,1-a])/2,
                 (1-p)*np.outer(abs(v)**2,D[:,j]).ravel()]

def budget(eps=0.,delta=tv):
    if not 0<=eps<=.5 or not 0<=delta<=1:
        raise ValueError("budget")
    return max([0.]+[best(p)[0]+delta*(2*p+np.ptp(w)*(1-p))
                     for p in (.5-eps,.5+eps)])

def audit(indices,expected,eps=0.,delta=tv):
    a=np.asarray(indices)
    if (a.ndim!=1 or len(a)!=expected or expected<=0 or a.dtype.kind not in "iu"
        or a.min() < -1 or a.max()>7):
        raise ValueError('expected one valid integer per locked slot')
    v=np.where(a==-1,-2.,score[a])-budget(eps,delta)
    factors=1+stake*v
    if factors.min()<=0:
        raise ArithmeticError('invalid bet')
    path=np.cumsum(np.log(factors))
    exceed=np.flatnonzero(path>=log(1/alpha))
    return dict(slots=len(a),missing=int((a==-1).sum()),mean=float(v.mean()),
                final_log=float(path[-1]),peak_log=float(max(0,path.max())),
                first=int(exceed[0]+1) if len(exceed) else None)

def fair_boundary(x=None):
    a,b=np.array([.2,.2,.6]),np.array([.24,.16,.6])
    if x is None:
        x=np.sqrt(a*b).sum()
    return np.r_[(1+x)/4,(1-x)/4,(D@a)/4,(D@b)/4]

def paired(n,rng):
    # First trial prepares +X and erases; the next uses the predictable basis.
    first=rng.integers(0,2,n)
    out=np.zeros((n,2),int)
    out[:,0]=np.where(first==0,0,4+3*rng.integers(0,2,n))
    out[:,1]=np.where(first==0,2+rng.binomial(1,2/3,n),0)
    return out.ravel()

def switching(n,rng):
    # Earlier X minus results switch future memory sector
    p=np.array([probs(.5,i,np.array([1,t])/sqrt(1+t*t))
                for i,t in enumerate(tau)])
    c=p.cumsum(axis=1)
    c[:,-1]=1.
    u=rng.random(n)
    state=0
    out=np.zeros(n,int)
    for i,r in enumerate(u):
        k=c[state].searchsorted(r)
        out[i]=k
        if k==1:
            state=(state+1)%3
        if k==7:
            state=0
    return out

def preparation(z):
    # a Z flip succeeds, but Z basis is drawn with probability z
    if not 0<=z<=1:
        raise ValueError("axis weight")
    return float(np.linalg.eigvalsh(.5*(X-np.diag(w@[z,1-z,0])))[-1])

def afterpulse(k):
    # re-register prior plus on a current X trial with probability k
    return [float(np.linalg.eigvalsh(.5*((1-k)*X+k*I-np.diag([t,1/t])))[-1])
            for t in tau]

def tilt(angle):
    return max(float(np.linalg.eigvalsh(.5*(np.cos(angle)*X+np.sin(angle)*Z
                                           -np.diag([t,1/t])))[-1]) for t in tau)

def tag(e):
    # opposite coherent leakage phase in X & Z preparations
    a,b = np.array([sqrt(1-e),sqrt(e)]),np.array([sqrt(1-e),-sqrt(e)])
    h = np.outer(a,a)-np.outer(b,b)
    dist = np.linalg.eigvalsh(h)[-1]
    if dist>1+1e-12:
        raise ArithmeticError("trace distance")
    dist = min(dist,1.)
    # Projectively guess setting; feed the optimal control policy given guess
    return dict(distance=float(dist),guess_gain=float(sum(best((1+s*dist)/2)[0]
                                                 for s in (-1,1))/2))

def sentinel(n=400000):
    rng=np.random.default_rng(seed+1)
    audit_bit=rng.random(n)<.10
    # Common potential electronic overwrites, independent of the audit coin.
    burst=(np.arange(n)%10000)<1000
    fault=burst&(rng.random(n)<.03)
    result={}
    for name,p in [('ordinary',fair_boundary()),('splice',fair_boundary(.9999))]:
        raw=rng.choice(8,n,p=p)
        observed=np.where(fault,3,raw)
        h=np.where(audit_bit,-9*np.ptp(score)*fault,score[observed])
        # minimum factor 1-.04*9*range > 0
        log_path=np.cumsum(np.log1p(stake*h))
        result[name]=dict(bursts=int(fault.sum()),seen=int((fault&audit_bit).sum()),
                          unchecked=audit(observed,n,delta=0)['peak_log'],
                          checked=float(max(0,log_path.max())))
    return result

def controls():
    e=.0001
    angle=np.pi/180
    a,b=.002,.00015
    return {
      '12':dict(z_scan=[preparation(z) for z in [0,1/3,.35,.5,1.]]),
      '13':dict(conditional=afterpulse(.1),blind=afterpulse(0.)),
      '14':dict(coherent=tag(e),incoherent=e),
      '15':dict(common=tilt(0),relative=tilt(angle),opposite=tilt(-angle)),
      '16':dict(zero_needed=int(np.ceil(log(a)/np.log1p(-b))),
                zero_upper=float(-np.expm1(log(a)/100000)),rare_miss=(1-.00005)**100000),
      '17':sentinel()}

def run():
    rng=np.random.default_rng(seed)
    n=400000
    spoof=rng.choice(8,n,p=fair_boundary(.9999))
    pairs=paired(n//2,rng)
    lost=spoof.copy()
    lost[::1000]=-1
    null=rng.choice(8,n,p=fair_boundary())
    mask=(null==1)|(null==2)|(null==7)
    obs=null.copy()
    obs[mask]=-1
    grid=np.linspace(0,1,501)
    errs=[]
    for p in grid:
        val,j,v=best(p)
        errs.append(abs(probs(p,j,v)@score-val))
    return {
      '08':dict(bound=budget(),boundary=audit(null,n),
                feedback=audit(switching(n,rng),n),spliced=audit(spoof,n)),
      '09':dict(expected=(1-sqrt(.8))/4,paired=audit(pairs,n,delta=0),
                conditional=audit(pairs,n,.5,0)),
      '10':dict(max_error=max(errs),penalty={str(e):budget(e,0) for e in (0,.001,.01,.1,.5)},
                endpoints=[best(p)[0] for p in (0,.5,1)]),
      '11':dict(dropped=audit(null[~mask],int((~mask).sum())),
                filled=audit(obs,n),lossy_splice=audit(lost,n)),**controls()}

if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))
