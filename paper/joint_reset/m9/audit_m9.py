"""M9: carrier constraints in a two-excitation effective memory. Synthetic only."""
import platform
import json
import numpy as np
import cvxpy as cp
import clarabel
import scipy
from scipy.linalg import expm

SEED = 150901
I = np.eye(2)
X = np.array([[0,1],[1,0]])
Y = np.array([[0,-1j],[1j,0]])
Z = np.diag([1.,-1.])
aa, ab, ba, bb = np.eye(4)
T = (ab+ba)/np.sqrt(2)
S = (ab-ba)/np.sqrt(2)
sym = np.stack([aa,T,bb])
SWAP = np.eye(4)[[0,2,1,3]]
J = [(np.kron(p,I)+np.kron(I,p))/2 for p in [X,Y,Z]]
L = [sym@j@sym.T for j in J]


def defect(K,out):
    ds = [l@K-K@j for l,j in zip(out,J)]
    return dict(isometry=float(np.linalg.norm(K.conj().T@K-np.eye(4))),
                commutator=[float(np.linalg.norm(d,2)) for d in ds],
                singlet=float(np.linalg.norm(K@S)**2),
                response_ab=float(np.linalg.norm(K@ab)**2),
                response_ba=float(np.linalg.norm(K@ba)**2),
                singular_values=np.linalg.svd(K,compute_uv=False).tolist(),
                half_sum_sq=float(sum(np.linalg.norm(d,2)**2 for d in ds)/2))


def neutral(e):
    """Symmetric compression plus a singlet leak into the m=0 state with flag 1."""
    if not 0<=e<=1:
        raise ValueError('amplitude')
    K = np.kron(sym,I[:,0,None])+e*np.outer(np.kron(np.eye(3)[1],I[1]),S)
    return K,[np.kron(l,I) for l in L]


def covariant():
    """Environment representation 0 + 1. Singlet embedded in spin 1 x spin 1."""
    E = np.eye(4)
    K = np.kron(sym,E[:,0,None])
    omega = sum(np.kron(np.eye(3)[i],E[3-i])*(-1)**i for i in range(3))/np.sqrt(3)
    K += np.outer(omega,S)
    out=[]
    for l in L:
        g=np.zeros((4,4),complex)
        g[1:,1:]=l
        out.append(np.kron(l,np.eye(4))+np.kron(np.eye(3),g))
    return K,out


def intertwiner_dim(out):
    """Column vectorization of Gout K - K Gin."""
    n=len(out[0])
    d=np.vstack([np.kron(np.eye(4),l)-np.kron(j.T,np.eye(n)) for j,l in zip(J,out)])
    return int(n*4-np.linalg.matrix_rank(d,tol=1.e-10))


def transfer():
    """One excitation per cell. Locations optical/material x color.
    Resonant full writes at both cells, exchange on material pair only, inverse read.
    """
    w=expm(-1j*np.pi/2*np.kron(X,I))
    W=np.kron(w,w)
    proj=[np.kron(np.eye(4)[:,2*i:2*i+2],np.eye(4)[:,2*i:2*i+2]) for i in (0,1)]
    P,M=proj
    G=M@SWAP@M.T
    charges=[]
    for p in [X,Y,Z]:
        j=np.kron(I,p/2)
        charges.append(np.kron(j,np.eye(4))+np.kron(np.eye(4),j))
    rows=[]
    inp=P@ab
    stored=W@inp
    for theta in (0.,np.pi/8,np.pi/4,np.pi/2):
        u=W.conj().T@expm(-1j*theta*G)@W
        v=P.T@u@inp
        rows.append(dict(theta=theta,ordered=float(abs(ab@v)**2),
                         reversed=float(abs(ba@v)**2),
                         phase_error=float(np.linalg.norm(v-(np.cos(theta)*ab-1j*np.sin(theta)*ba))),
                         occupation=float(abs(aa@v)**2+abs(bb@v)**2),
                         collective_error=float(max(np.linalg.norm(u@j-j@u) for j in charges))))
    return dict(stored_population=float(np.linalg.norm(M.T@stored)**2),
                optical_empty_error=float(np.linalg.norm(stored-M@(M.T@stored))),rows=rows)


def response_floor(q,p):
    if not 0<=q<=1 or not .5<=p<=1:
        raise ValueError('domain')
    return max(0.,2*q-1,q*(1-2*np.sqrt(p*(1-p))))


def best(q,s):
    if not (0<q<=1 and 0<=s<=1 and 2*q<=1+s+1.e-14):
        raise ValueError('infeasible')
    m=min(q,s)
    return .5+np.sqrt(m*(2*q-m))/(2*q)


def povm(q,s):
    """Optimize effects on span(T,S), then check the explicit construction."""
    p=best(q,s)
    plus=np.array([1.,1.])/np.sqrt(2)
    minus=Z@plus
    a,b=[cp.Variable((2,2),symmetric=True) for _ in range(2)]
    obj=(cp.trace(np.outer(plus,plus)@a)+cp.trace(np.outer(minus,minus)@b))/2
    con=[a>>0,b>>0,I-a-b>>0,cp.trace(a+b)==2*q,(a+b)[1,1]<=s]
    prob=cp.Problem(cp.Maximize(obj),con)
    prob.solve(solver="CLARABEL",tol_gap_abs=1.e-10,tol_gap_rel=1.e-10,tol_feas=1.e-10)
    if prob.status!='optimal':
        raise RuntimeError(prob.status)
    m=min(q,s)
    K=np.diag(np.sqrt([2*q-m,m]))
    attained=(abs(plus@K@plus)**2+abs(minus@K@minus)**2)/(2*q)
    return dict(q=q,s=s,formula=float(p),realized=float(attained),
                sdp=float(prob.value/q),gap=float(abs(prob.value/q-p)),
                violation=float(max(np.max(c.violation()) for c in con)))


def memory_access(K):
    """Order recovery before and after losing the environment."""
    a,b=[(K@v).reshape(3,-1) for v in (ab,ba)]
    diff=a@a.conj().T-b@b.conj().T
    env=a.conj().T@a-b.conj().T@b
    return dict(env_success=float(.5+np.linalg.svd(env,compute_uv=False).sum()/4),
                cell_success=float(.5+np.linalg.svd(diff,compute_uv=False).sum()/4),
                inverse_error=float(np.linalg.norm(K.conj().T@K-np.eye(4))))


def phase_trial(K,r):
    """Random local phase on the auxiliary, unrecorded vs available classical bit."""
    if not 0 <= r <= 1: raise ValueError("probability")
    d=K.shape[0]//3
    z=np.kron(np.eye(3),np.diag([1.]+[-1.]*(d-1)))
    states=[]
    flags=[]
    for x in [ab,ba]:
        v=K@x
        rho=np.outer(v,v.conj())
        a,b=(1-r)*rho,r*z@rho@z.conj().T
        states.append(a+b)
        flags.append(np.kron(np.diag([1.,0.]),a)+np.kron(np.diag([0.,1.]),b))
    def optimum(pair):
        return float(.5+np.linalg.norm(pair[0]-pair[1],ord='nuc')/4)
    def material(rho):
        return np.trace(rho.reshape(3,d,3,d),axis1=1,axis2=3)
    fixed=sum((v.conj()@rho@v).real for v,rho in zip((K@ab,K@ba),states))/2
    return dict(r=r,hidden=optimum(states),revealed=optimum(flags),
                cell=optimum([material(x) for x in states]),fixed=float(fixed),
                population_change=float(np.max(abs(np.diag(states[0])-abs(K@ab)**2))))


def ordinary_alias():
    # SWAP before a label-order measurement and ordinary symmetric confusion.
    # A second coherent measurement resolves the degeneracy.
    vals=[]
    for t in (0.,np.pi/8,np.pi/4,np.pi/2):
        x=np.array([np.cos(t),-1j*np.sin(t)])
        coherent=np.outer(x,x.conj())
        incoherent=np.diag([1-np.sin(t)**2,np.sin(t)**2])
        vals.append(dict(angle=t,order_error=float(np.max(abs(np.diag(coherent-incoherent)))),
                         y_coherent=float(np.trace(Y@coherent).real),
                         y_incoherent=float(np.trace(Y@incoherent).real)))
    return vals


def stress(rng,n=3000):
    """History-dependent instruments, including no-click, random labelling errors."""
    worst,slack=0.,1.
    for k in range(n):
        a=rng.normal(size=(8,2))+1j*rng.normal(size=(8,2))
        v=np.linalg.qr(a)[0]
        A=v[:3].conj().T@v[:3]
        B=v[3:6].conj().T@v[3:6]
        flip=rng.uniform(0,.2)
        A,B=(1-flip)*A+flip*B,(1-flip)*B+flip*A
        u=np.array([1.,1.])/np.sqrt(2)
        w=Z@u
        r=(u@A@u+w@B@w).real/2
        e=(u@B@u+w@A@w).real/2
        q=r+e
        s=(A+B)[1,1].real
        slack=min(slack,s-response_floor(q,max(r,e)/q))
        worst=max(worst,abs(np.trace(A+B).real-2*q))
    return dict(n=n,trace_error=float(worst),minimum_slack=float(slack))


def blind_example(rng):
    """One conditional protocol. A neutral ordinary order flag passes the test.
    No label-specific interpretation. Three one-sided confidence bounds on average conditional probabilities.
    """
    n=50000
    eta=.86
    # drift, dark guesses, and cross-talk, all common across randomized preparations
    # 3 equiprobable input types. Score only after averaging all n pre-eligible gates.
    R=E=s=0
    last=False
    for k in range(n):
        i=int(rng.integers(3))
        ok=rng.random() < eta+.03*np.sin(2*np.pi*k/4000)-.04*last
        dark=(not ok) and rng.random()<.025
        err=rng.random() < (.5 if dark else .03+.04*last)
        last=bool(ok or dark)
        if not last:
            continue
        if i==2:
            s+=1
        elif err:
            E+=1
        else:
            R+=1
    return scores(R,E,s,n)


def scores(R,E,s,n):
    if any(type(k)!=int or k<0 for k in [R,E,s,n]) or not n or R+E+s>n:
        raise ValueError('invalid counts')
    vals=np.array([1.5*R,1.5*E,3*s])/n
    radii=np.array([1.5,1.5,3.])*np.sqrt(np.log(3/.01)/(2*n))
    low=max(0.,vals[0]-radii[0])
    high=vals[1]+radii[1]
    floor=max(0.,2*low-1,max(0.,np.sqrt(low)-np.sqrt(high))**2)
    # computed on averaged predictable probabilities, using only lower bound on R.
    return dict(n=n,raw=[R,E,s],rates=vals.tolist(),radii=radii.tolist(),
                lower_by_order=float(floor),minus_lower=float(max(0.,vals[2]-radii[2])))


def capacity(n,k):
    """Maximal-spin projector in the fixed-weight subspace via J- J+."""
    from itertools import combinations
    from math import comb
    if not 1<=k<=n:
        raise ValueError('domain')
    cols=list(combinations(range(n),k))
    idx={s:i for i,s in enumerate(combinations(range(n),k-1))}
    plus=np.zeros((len(idx),len(cols)))
    for j,subset in enumerate(cols):
        for b in range(k):
            plus[idx[subset[:b]+subset[b+1:]],j]=1
    m=n/2-k
    eig,V=np.linalg.eigh(plus.T@plus+m*(m+1)*np.eye(len(cols)))
    top=V[:,abs(eig-n*(n+2)/4)<1e-8]
    return dict(n=n,k=k,orders=len(cols),rank=top.shape[1],bound=1/comb(n,k),
                error=float(np.max(abs(top@top.T-1/comb(n,k)))))


def run():
    rng=np.random.default_rng(SEED)
    K,o=covariant()
    return dict(seed=SEED,versions=[platform.python_version(),np.__version__,scipy.__version__,
                                    cp.__version__,clarabel.__version__],
        capacity=[capacity(n,n//2) for n in range(2,11)],
        transfer=transfer(),no_flag=defect(sym,L),
        neutral=[dict(e=e,**defect(*neutral(e))) for e in (0.,.1,.3,.8,1.)],
        nontrivial=defect(K,o),access=[memory_access(neutral(1.)[0]),memory_access(K)],
        intertwiner_dimensions=[intertwiner_dim(x) for x in (L,neutral(0.)[1],o)],
        optimal=[povm(q,s) for q,s in ((.15,.03),(.3,.4),(.45,.01),(.45,.2),
                 (.55,.25),(.6,.4),(.7,.55),(.8,.7),(.86,.8),(.9,.95))],
        required=[dict(q=q,p=p,s=float(response_floor(q,p))) for q,p in
                  ((.8,.9),(.8,.99),(.8,1.),(.4,1.),(.4,.95))],
        phase=[[phase_trial(V,r) for r in (0.,.25,.5,.75,1.)] for V in (neutral(1.)[0],K)],
        ordinary=ordinary_alias(),random=stress(rng),synthetic=blind_example(rng))


if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))
