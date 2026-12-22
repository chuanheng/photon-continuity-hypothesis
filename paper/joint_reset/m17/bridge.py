"""M17. Control first, target second. No real observations."""
import json
from math import sqrt, acos, cos, pi, log
import numpy as np
seed = 221700
I = np.eye(2)
X,Y,Z = np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
axes = (X,Y,Z)
G = np.array([[1,-.5,0],[0,1.5,0],[0,0,1.]])
D = np.array([[1,1/3,0],[0,2/3,0],[0,0,1.]])
pc,pm = np.array([[.20,.20,.60],[.24,.16,.60]])
B = np.sqrt(pc*pm).sum()
N = 20000000
TV = .00015

def root(A):
    v,U = np.linalg.eigh(A)
    return (U*np.sqrt(v.clip(min=0)))@U.conj().T

def trace_norm(A):
    return np.linalg.svd(A,compute_uv=False).sum()

def stress():
    rng = np.random.default_rng(seed)
    gaps = []
    for k in (1,3,7):
        for _ in range(300):
            A = rng.standard_normal((6,k))+1j*rng.standard_normal((6,k))
            T = A@A.conj().T/np.linalg.norm(A)**2
            L,R = T[:3,:3],T[3:,3:]
            p = L.trace().real
            lower = abs(T[:3,3:].trace())/sqrt(p*(1-p))
            gaps.append(trace_norm(root(L/p)@root(R/(1-p)))-lower)
    return dict(min_slack=min(gaps),max_slack=max(gaps))

def branch(v,l,r):
    if not 0<=v<=1 or not 0<=l<=1 or not 0<=r<=1:
        raise ValueError('invalid')
    k = sqrt(l*r)
    if v>k+sqrt((1-l)*(1-r))+1e-14:
        return None
    return max(0.,(v-sqrt((1-l)*(1-r)))/k) if k else None

def monitor(obs,offset,axis):
    # for POVM contrast A satisfying ||A-X|| <= offset+axis
    if abs(obs)>1 or min(offset,axis)<0:
        raise ValueError('contrast')
    return max(0.,abs(obs)-offset-axis)

def photon(v,mu,g2):
    if not (0<=v<=1 and mu>=0 and g2>=0):
        raise ValueError('moments')
    if v>mu:
        raise ValueError("contrast exceeds nonvacuum ceiling")
    fraction = min(1,mu*mu*g2/2)
    return max(0.,1-(1-v)/(1-fraction)) if fraction<1 else 0.

def bridge(v,dc,dm):
    if not all(0<=u<=1 for u in (v,dc,dm)):
        raise ValueError('fidelity')
    return cos(min(pi/2,acos(v)+acos(dc)+acos(dm)))

def sectors(t):
    # t=1 maximal positive coherence, t=-1 opposite phase
    return np.array([[[p,u*sqrt(p*r)],[u*sqrt(p*r),r]]
                     for p,r,u in zip(pc,pm,t,strict=True)])/2

def measure(S):
    return np.array([[(S@((I+sign*a)/2)).trace(axis1=1,axis2=2).real
                      for sign in (1,-1)] for a in axes])@D.T

def invert(P):
    if P.shape!=(3,2,3) or not np.isfinite(P).all() or P.min()<-1e-12:
        raise ValueError('input')
    p = P@G.T
    m = p.sum(1)
    if abs(m-m[0]).max()>1e-12 or abs(m[0].sum()-1)>1e-12:
        raise ValueError('marginals')
    return (np.einsum('i,jk->ijk',m[0],I)+np.einsum('ai,ajk->ijk',p[:,0]-p[:,1],axes))/2

def adversary():
    # outcome and control prepared jointly by a device given the axis
    p = D@pc
    T = np.array([a*(I+b*X)/2 for a,b in zip(p,[.9,-.9,0])])
    P = np.array([[(T@((I+s*a)/2)).trace(axis1=1,axis2=2).real
                   for s in (1,-1)] for a in axes])
    R = invert(P)
    return dict(table=P.tolist(),raw_min=np.linalg.eigvalsh(T).min(),
                virtual_min=np.linalg.eigvalsh(R).min(),x=np.trace(X@T.sum(0)).real)

def weights():
    t = np.sqrt(pm/pc)
    return np.stack([t@G,(1/t)@G])

def decision(z,x,n=N,tv=TV):
    for a,shape in [(z,(2,3)),(x,(2,))]:
        if a.shape!=shape or a.dtype.kind not in 'iu' or a.min()<0 or a.sum()!=n:
            raise ValueError("counts")
    if n<=0 or not 0<=tv<=1:
        raise ValueError('budget')
    w = weights()
    margin = ((int(x[0])-int(x[1]))-(z*w).sum())/n
    debit = (2+np.ptp(w))*(sqrt(log(2/.008)/(2*n))+tv)
    return float(margin),float(debit)

def trials():
    rng = np.random.default_rng(seed+1)
    prob = measure(sectors([1]*3))[2]
    def draw(v):
        z = rng.multinomial(N,prob.ravel()).reshape(2,3)
        x = rng.multinomial(N,[(1+v)/2,(1-v)/2])
        gap,cost = decision(z,x)
        return dict(z=z.tolist(),x=x.tolist(),gap=gap,debit=cost,lower=gap-cost)
    sample = draw(.9999)
    rates = [sum(draw(v)['lower']>0 for _ in range(2000)) for v in (B,.9999)]
    return dict(n=N,TV=TV,weights=weights().tolist(),sample=sample,rejections=rates)

def run():
    C = np.ones((2,2))/2
    tag = np.diag([1,0,0,1])/2
    T = sectors([1,-1,1])
    P = measure(T)
    R = invert(P)
    obs = .9998
    eta = .997
    g2 = .001
    return {
      '98':dict(raw=2*sqrt(.4*.6)*.9995,**stress()),
      '99':dict(before=float(np.trace(X@C).real),
                after=np.trace(np.kron(X,I)@tag).real,tag_distance=trace_norm(Z)/2),
      '00':dict(common=branch(.999,.4,.4),rare=branch(.999,.001,.001)),
      '01':dict(observed=obs,lower=monitor(obs,.0002,.0005),fake=(1-eta)/(1+eta)),
      '02':dict(max_multi=.9**2*g2/2,incompatible_v=.999,max_v=.9,compatible_lower=photon(.89,.9,g2),moment_lower=.89/.9),
      '03':dict(near=bridge(.9998,.99995,.99995),far=bridge(.9998,.9998,.9998),
                critical=cos((acos(B)-acos(.9998))/2)),
      '04':dict(aggregate=np.trace(X@T.sum(0)).real,envelope=B,
                signed=np.trace(T@X,axis1=1,axis2=2).real.tolist()),
      '05':dict(reconstruction=abs(R-T).max(),residual=abs(P-measure(R)).max(),
                min_eigen=np.linalg.eigvalsh(R).min()),
      '06':adversary(),
      '07':trials()}

if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))
