"""M16. Aggregate over six equiprobable inputs, never condition on clicks."""
import json
from math import acos, asin, cos, sin, sqrt, pi, log
import numpy as np

I = np.eye(2)
X,Y,Z = np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
states = np.array([(I+s*a)/2 for a in (X,Y,Z) for s in (1,-1)])
q0 = .4
seed = 221600
n = 2000000
tv = .0005
cert = .999
scores = np.array([[1,-.5,0],[0,1.5,0],[0,0,1]])

def rows(K):
    out = sum(k@states@k.conj().T for k in K)
    c = np.trace(states@out,axis1=1,axis2=2).real
    q = np.trace(out,axis1=1,axis2=2).real
    return np.column_stack([c,q-c,1-q])

def phase(lam,q=q0):
    return [sqrt(q*(1+lam)/2)*I, sqrt(q*(1-lam)/2)*Z]

def hidden(weight,enabled):
    return rows([sqrt(1-weight)*k for k in phase(0)] +
                [sqrt(weight)*k for k in phase(int(enabled))])

def affinity(a,b):
    return np.sqrt(np.maximum(0,np.asarray(a)*b)).sum()

def virtual(q,w):
    return np.array([(q+w)/2,(q-w)/2,1-q])

def bound(q,w,r,s):
    if not (0<=q<=1 and abs(w)<=q and 0<=r<=1 and 0<=s<=1):
        raise ValueError("unphysical")
    floor = sqrt((1-q)*(1-r))
    if s>floor+sqrt(q*r)+1e-14:
        return None
    if not q*r:
        return [-r,r]
    a = acos(sqrt((1+w/q)/2))
    d = acos(np.clip((s-floor)/sqrt(q*r),0,1))
    return [r*cos(2*min(pi/2,a+d)), r*cos(2*max(0,a-d))]

def stress():
    rng = np.random.default_rng(seed)
    def rand(shape):
        return rng.normal(size=shape)+1j*rng.normal(size=shape)
    gaps,errors,tight = [],[],[]
    for _ in range(1000):
        U = np.linalg.qr(rand((12,4)))[0].reshape(4,3,2,2)
        P = np.linalg.qr(rand((2,2)))[0]
        s = rng.random()
        V = P @ [s,sqrt(1-s*s)]
        ps = []
        for v in (P[:,0],V):
            K = U[:,:2]@v
            p = scores@rows(K).mean(0)
            ps.append(p)
            errors.append(abs(p[0]-sum(abs(np.trace(k))**2 for k in K)/4))
        gaps.append(affinity(*ps)-s)
        q,r = rng.random(2)
        w = q*rng.uniform(-1,1)
        lim = bound(q,w,r,s)
        if lim is not None:
            for z in lim:
                target = virtual(r,z)
                got = scores@rows([sqrt(target[0])*I,sqrt(target[1])*Z]).mean(0)
                tight.append(max(abs(got-target).max(),s-affinity(virtual(q,w),got)))
    return dict(min_gap=min(gaps),bell_error=max(errors),edge_error=max(tight),edges=len(tight))

def residual(b,s):
    return sin(min(pi/2,asin(sqrt(b))+acos(s)))**2

def beam(t,w,k):
    x = np.linspace(-12,12,24001)
    f = np.exp(-x*x/4)
    g = np.exp(-(x-t)**2/4+1j*(w*x+k*x*x))
    return abs(np.vdot(f,g))/(np.linalg.norm(f)*np.linalg.norm(g))

def upper(counts,N=n,system=tv):
    a = np.array(counts)
    if a.shape!=(2,3) or a.dtype.kind not in "iu" or a.min()<0 or (a.sum(1)!=N).any() or N<=0 or system<0:
        raise ValueError("invalid allocation")
    est = a@scores.T/N
    rad = (sqrt(log(12/.008)/(2*N))+system)*np.ptp(scores,axis=1)
    lo,hi = np.maximum(est-rad,0),np.minimum(est+rad,1)
    if (lo>hi).any() or (lo.sum(1)>1).any() or (hi.sum(1)<1).any():
        raise ValueError("no physical interval")
    gap = np.maximum(0,np.sqrt(lo).max(0)-np.sqrt(hi).min(0))
    return 1-gap@gap/2

def trial():
    rng = np.random.default_rng(seed+1)
    a,b = (hidden(x,True).mean(0) for x in (0,.2))
    def observed(p):
        # symmetric electronic swapping
        c,e,l = p
        return [.999*c+.001*e,.999*e+.001*c,l]
    def draw(m):
        return np.stack([rng.multinomial(n,observed(p)) for p in (a,m)])
    c = draw(b)
    rate = [sum(int(upper(draw(m))<cert) for _ in range(1000)) for m in (a,b)]
    return dict(counts=c.tolist(),B_upper=upper(c),reject_per_1000=rate,
                max_TV=max(.001*abs(p[0]-p[1]) for p in (a,b)))

def run():
    ca,cb,ma,mb = [hidden(x,t) for x in (0,.2) for t in (False,True)]
    a,b = ca.mean(0),mb.mean(0)
    # retained classical key, controlled undo or discard
    joint = [sum(np.kron(states[i],states[i^j]) for i in (2,3))/2 for j in (0,1)]
    tr = lambda h: np.linalg.svd(h,compute_uv=False).sum()/2
    dt,dw,k = .08,.04,.05
    t = np.linspace(0,2,201)
    W = q0*np.sin(2*.08*np.minimum(t,2-t))
    rz = (I-1j*Z)/sqrt(2)
    def xy(ks):
        return np.trace(Y@sum(k@states[0]@k.conj().T for k in ks)).real
    return {
      '88':dict(cal_diff=abs(ca-cb).max(),A=ma.tolist(),B=mb.tolist(),means=[a.tolist(),b.tolist()]),
      '89':dict(raw=affinity(a,b),threshold=affinity(scores@a,scores@b),
                interval=bound(.4,0,.4,cert),**stress()),
      '90':{str(q):bound(q,0,q,cert) for q in (1,.4,.01,.001)},
      '91':dict(event=residual(.001,cert),amplitude=(sqrt(.001)+.04)**2,
                naive=.001+.04**2),
      '92':dict(local=tr(np.trace((joint[0]-joint[1]).reshape(2,2,2,2),axis1=0,axis2=2)),
                joint=tr(joint[0]-joint[1]),corr=[np.trace(h@np.kron(Y,Y)).real for h in joint]),
      '93':{str(d):min(1,.002/sin(d*pi/180)) for d in [1,5,30,90]},
      '94':dict(peak=W.max(),end=W[-1],hidden=sin(2*acos(cert))*.4),
      '95':dict(shift=beam(dt,dw,0),chirp=beam(0,0,k),
                error=max(abs(beam(dt,dw,0)-np.exp(-dt**2/8-dw**2/2)),
                          abs(beam(0,0,k)-(1+4*k*k)**(-.25)))),
      '96':trial(),
      '97':dict(matched=abs(rows(phase(0))-rows([sqrt(.4)*rz])).max(),
                cross=[xy(ks) for ks in (phase(0),[sqrt(.4)*rz])])}

if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))
