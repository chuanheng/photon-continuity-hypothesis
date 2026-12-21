"""M15. All data synthetic. Per-trigger scores for a heralded qubit subchannel."""
import json
import platform
import numpy as np
import scipy
from scipy.linalg import expm, eigh
from scipy.optimize import linprog

SEED=210015
I=np.eye(2,dtype=complex)
X,Y,Z=P=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]],complex)
R=np.array([(I+s*p)/2 for p in P for s in (1,-1)])
phi=np.eye(2).reshape(-1)/np.sqrt(2)

def law(q,w):
    return np.array([(2*q+w)/3,(q-w)/3,1-q])

def metrics(k,states=R,read=R):
    """Six real experiments and an independent Choi calculation. Output axes ix = +/- X,Y,Z."""
    k=np.asarray(k)
    effect=sum(v.conj().T@v for v in k)
    if np.linalg.eigvalsh(effect)[-1]>1+1e-10:
        raise ValueError('not a trace-decreasing channel')
    out=sum(v@states@v.conj().T for v in k)
    c=(read@out).trace(axis1=1,axis2=2).real
    q=out.trace(axis1=1,axis2=2).real
    v=np.stack([c,q-c,1-q],axis=1)
    a,e,_=v.mean(axis=0)
    J=sum(np.outer(y,y.conj()) for y in [np.kron(I,t)@phi for t in k])
    return dict(rows=v.tolist(),q=float(a+e),W=float(a-2*e),
                choi_W=float((2*phi@J@phi-J.trace()).real),
                q_range=[float(q.min()),float(q.max())])

def dual(q,b,angle=0):
    """Two resolved environment outcomes, each amplitude has rank-one core plus residual."""
    if not 0<=b<=q<=1: raise ValueError('weights')
    a=np.sqrt(q-b)
    z=np.exp(1j*angle)*np.sqrt(b)
    return np.array([np.diag([a,z]),np.diag([z,a])])

def cap(q,b):
    if not 0<=q<=1+1e-10 or b<0: raise ValueError('budget')
    return q if 2*b>=q else 2*np.sqrt(b*(q-b))

def cost(q,w):
    if not 0<=w<=q<=1: raise ValueError('witness')
    return 0. if w==0 else w*w/(2*(q+np.sqrt((q-w)*(q+w))))

def frames():
    k=dual(.4,.004)
    u=expm(-1j*Y*np.pi/4)
    rotated=u@k@u.conj().T
    mismatch=u@k
    return {key:metrics(t) for key,t in [('A',k),('B',rotated),('output_only',mismatch),
                                        ('aligned',u.conj().T@mismatch)]}

def filtering():
    s=metrics([np.diag([1.,.2])@expm(-1j*Y*np.pi/8)])
    r=np.array(s['rows'])
    # Z read-and-reprepare only if source leaks that Z was requested.
    zonly=np.array([[0.,0.,1.]]*4+[[1.,0.,0.]]*2)
    return dict(filter=s,naive=float(np.mean(r[:,0]/r[:,:2].sum(1))),
                correct_over_answers=float(r[:,0].sum()/r[:,:2].sum()),
                leaked_basis=zonly.tolist(),leaked_W=float(zonly[:,0].mean()),
                honest_Z=metrics(dual(1.,0.)))

def stress(rng,n=1500):
    gaps=[]
    errs=[]
    for _ in range(n):
        z=lambda shape:rng.normal(size=shape)+1j*rng.normal(size=shape)
        a=z((4,2,1))@z((4,1,2))
        b=z((4,2,2))*rng.uniform(.001,.75)
        scale=np.linalg.norm((a+b).reshape(-1,2),2)/rng.uniform(.2,.95)
        k=(a+b)/scale
        m=metrics(k)
        budget=np.linalg.norm(b/scale)**2/2
        gaps.append(cap(m['q'],budget)-m['W'])
        errs.append(abs(m['W']-m['choi_W']))
    return dict(n=n,min_slack=float(min(gaps)),max_choi_error=float(max(errs)),
                tight=[dict(q=q,b=b,limit=cap(q,b),value=metrics(dual(q,b))['W'])
                       for q,b in [(.4,0),(.4,.004),(.4,.2),(.17,.0001)]])

def phases():
    q,b=.4,.004
    k=[dual(q,b,t) for t in np.arange(4)*np.pi/2]
    # distinct environmental records for the core and the bypass
    z=np.concatenate([dual(q-b,0), np.sqrt(b)*I[None,:,:]])
    return dict(coherent=[metrics(y)['W'] for y in k],
                blind=metrics(np.concatenate(k)/2)['W'],flagged=metrics(z)['W'],
                ordinary_incoherent_ceiling=b)

def monitor():
    # two complex modes monitored at one or two ports
    h=np.array([1.,1j])/np.sqrt(2)
    a=np.outer(h,h.conj())
    b=.3*(I-a)+a
    s=np.array([[1.,.2j],[-.2j,.8]])
    ans=[]
    s=s/3
    for m in (a/3,b/3):
        eig,v=eigh(m,s)
        w=v[:,0]
        ans.append(dict(basis_ratios=(m.diagonal()/s.diagonal()).real.tolist(),
                        minimum=float(eig[0]),monitor=float(np.vdot(w,m@w).real),
                        accepted=float(np.vdot(w,s@w).real),witness=[[x.real,x.imag] for x in w]))
    return ans

def detector():
    # Two blocks have different flip rates and different throughput.
    rows=[]
    for q,f in [(.65,.11),(.15,.01)]:
        z=metrics(dual(q,cost(q,.2*q)))
        m=np.array([[1-f,f,0],[f,1-f,0],[0,0,1]])
        obs=m@np.mean(z['rows'],axis=0)
        rows.append([q,f,z['W'],float(obs@[1,-2,0])])
    q,f,w,y=np.mean(rows,axis=0)
    return dict(blocks=rows,true_w=w,pooled_w=(y+f*q)/(1-2*f),
                stratified_w=float(np.mean([(t+p*x)/(1-2*p) for x,p,_,t in rows])),
                wrong_calibration_shift=float((y+f*q)/(1-2*f)-w))

def profile(q,w,b):
    # Maximize attainable W at each x. Compare exact global optimum with a dense scan.
    x=np.linspace(0,1,20001)
    u=np.where(x<=2*b,x,2*np.sqrt(b*np.maximum(0,x-b)))
    # For positive target violation the upper envelope suffices for global minimization.
    d=np.stack([(2*x+u)/3,(x-u)/3,1-x],axis=1)
    target=law(q,w)
    distances=np.abs(d-target).sum(axis=1)/2
    fit=metrics(dual(q,cost(q,min(w,cap(q,b)))))
    return dict(q=q,w=w,b=b,lower=max(0.,w-cap(q,b))/3,
                attained=float(np.abs(target-np.mean(fit['rows'],axis=0)).sum()/2),
                grid_boundary=float(min(distances)),argmin=float(x[distances.argmin()]))

def storage(q,lam):
    # Optical/material location x polarization x environment. One excitation.
    # Storage couples Z to Y_env. Environment starts in |0>.
    w=expm(-1j*np.pi/2*np.kron(X,np.eye(4)))
    mat=np.diag([0.,1.])
    u=expm(-.5j*np.arccos(lam)*np.kron(mat,np.kron(Z,Y)))
    read=w.conj().T@u@w
    k=np.sqrt(q)*read[:4,:4].reshape(2,2,2,2)[:,:,:,0].transpose(1,0,2)
    return k,float(np.linalg.norm(w[:4,:4])**2/4)

def alias():
    rows=[]
    for q in (.4,.25):
        for lam in (0.,.02,.2,.7,1.):
            k,left=storage(q,lam)
            m=metrics(k)
            ref=metrics(dual(q,cost(q,q*lam)))
            rows.append(dict(q=q,lam=lam,photons_left=left,W=m['W'],
                             max_cell=float(np.max(np.abs(np.array(m['rows'])-ref['rows'])))))
    return rows

def interval(c,e,n,b,sys_tv=.001,alpha=.001):
    if not all(isinstance(i,int) and i>=0 for i in (c,e,n)) or n==0 or c+e>n:
        raise ValueError('counts')
    if not (0<=sys_tv<=1 and 0<alpha<1 and b>=0): raise ValueError('budget')
    t=np.sqrt(np.log(1/alpha)/(2*n))+sys_tv
    l,h=max(0.,(c+e)/n-t),min(1.,(c+e)/n+t)
    a,d=(c-2*e)/n-3*t,(c-2*e)/n+3*t
    # Only interval endpoints needed for one-sided positive promises.
    return dict(counts=[c,e,n-c-e],q=[l,h],W=[a,d],ceiling=cap(h,b),b=b,
                gap_lower=max(0.,a-cap(h,b))/3,excess=a-cap(h,b),
                promise_margin=d-.15*l)

def trials(rng,n=120000):
    # Control experiment is illustrative. Use fresh random axis/sign every gate.
    records={}
    for name,lam in [('high',.2),('low',.02)]:
        sites=[]
        for j,q in enumerate((.40,.25)):
            z=metrics(storage(q,lam)[0])
            k=rng.integers(0,6,n)
            p=np.array(z['rows'])[k]
            # near-constant response plus predictable time drift and a small symmetric flip
            drift=.00045*np.sin(np.arange(n)*2*np.pi/3701+j)
            p[:,0]+=drift
            p[:,2]-=drift
            p[:,:2]=p[:,:2]@np.array([[.999,.001],[.001,.999]])
            u=rng.random(n)
            y=(u>=p[:,0]).astype(int)+(u>=p[:,:2].sum(1))
            c,e,_=np.bincount(y,minlength=3)
            z=interval(int(c),int(e),n,.0005)
            z['by_input']=[np.bincount(y[k==i],minlength=3).tolist() for i in range(6)]
            sites.append(z)
        records[name]=sites
    return records

def coverage():
    # finite ordinary family of arbitrary qubit channels is not discretized.
    # independent check: LP over Pauli channels for the phase-randomized EB+free mixture.
    q,w,b=.4,.08,.004
    A=np.column_stack([np.mean(metrics([p])['rows'],axis=0) for p in [I,*P]]+[[0,0,1]])
    target=law(q,w)
    # Pauli weights f0..f3, erasure, absolute deviations. f_i <= (q'+b)/2
    U=np.vstack([np.c_[A,-np.eye(3)],np.c_[-A,-np.eye(3)],
                 np.c_[2*np.eye(4)-np.ones((4,4)),np.zeros((4,4))]])
    lp=linprog([0]*5+[.5]*3,A_ub=U,b_ub=np.r_[target,-target,np.full(4,b)],
               A_eq=[([1]*5+[0]*3)],b_eq=[1.],bounds=(0,None),method='highs')
    if not lp.success: raise RuntimeError(lp.message)
    return dict(minimum_b=cost(q,w),fraction=cost(q,w)/q,
                flagged_tv=lp.fun,pauli_fit=lp.x[:5].tolist(),
                grid=[profile(q,w,b0) for b0 in [0.,.0005,.004,cost(q,w)]],
                unrestricted_tv=profile(q,w,q/2)['attained'])

def run():
    return dict(seed=SEED,versions=[platform.python_version(),np.__version__,scipy.__version__],
                frames=frames(),filtering=filtering(),stress=stress(np.random.default_rng(SEED)),
                phases=phases(),monitor=monitor(),detector=detector(),coverage=coverage(),
                alias=alias(),trials=trials(np.random.default_rng(SEED+1)))
if __name__=='__main__': print(json.dumps(run(),allow_nan=False,indent=2))
