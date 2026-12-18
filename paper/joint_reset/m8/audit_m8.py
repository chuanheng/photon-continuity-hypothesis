"""Two-route audit. Uses only published summary numbers from M7, never raw records."""
import json
import platform
from pathlib import Path
import numpy as np
import cvxpy as cp
import clarabel

SEED=150801
ROOT=Path(__file__).resolve().parent


def upper(F,h=.5,down=0.,up=0.):
    """No-error answer fraction on a dephased, accepted calibration ensemble."""
    if any(not 0<=x<=1 for x in [F,h,down,up]):
        raise ValueError('probability')
    L=max(0.,F-down)
    return min(1.,(h+up)/L) if L else 1.


def fixed(F,f,r):
    """Sharp zero-error cap for known reference f and relative rate r."""
    if not (0<=F<=1 and 0<=f<=1 and 0<r<=2):
        raise ValueError('domain')
    v=np.array([f,1-f])
    cross=r*np.array([F,1-F])-v
    if max(abs(cross)-v)>1e-12:
        raise ValueError('infeasible')
    return float(1-sum(abs(cross)))


def construct(correct,wrong,skip,cross):
    """Produce two balanced vectors with a joint answer/Bell-sector measurement.
    Sector index, answer (A,B,?), phase flag (+,-). Inputs are unconditional masses.
    """
    a,b,u,x=[np.asarray(t,float) for t in [correct,wrong,skip,cross]]
    if min(np.min(t) for t in [a,b,u]) < 0 or abs(sum(a+b+u)-1)>1e-8:
        raise ValueError('not masses')
    cap=u+2*np.sqrt(a*b)
    if max(abs(x)-cap)>1e-7:
        raise ValueError('insufficient overlap')
    v=np.clip(np.divide(x,cap,out=np.zeros_like(x),where=cap>0),-1,1)
    weights=np.stack([(1+v)/2,(1-v)/2],1)[:,None,:]
    A=np.sqrt(np.stack([a,b,u],1)[:,:,None]*weights/2)
    B=np.sqrt(np.stack([b,a,u],1)[:,:,None]*weights/2)*np.array([1.,-1.])
    return A,B


def stats(A,B):
    law=abs(A)**2+abs(B)**2
    test=abs(A+B)**2
    ref=law.sum()
    ans=law[:,:2].sum()
    good=(abs(A[:,0])**2+abs(B[:,1])**2).sum()
    return dict(f=float(law[0].sum()/ref),F=float(test[0].sum()/test.sum()),
                r=float(test.sum()/ref),q=float(ans/ref),
                p=float(good/ans) if ans>0 else None)


def saturate(F,h):
    if not 0<h<=F<=1:
        raise ValueError('domain')
    r=h/F
    return stats(*construct([h,r-h],[0.,0.],[0.,1-r],[0.,r-1]))


def analytic(F,h,q,g=1.):
    """Dual witness at any fixed positive price of a wrong answer, F>=1/2."""
    if not (.5<=F<=1 and 0<=h<=1 and 0<q<=1 and g>0):
        raise ValueError('dual domain')
    l,k=[(np.hypot(g,2*w)-g)/2 for w in (1-F,F)]
    return min(1.,float(1-(q*(F-k)-h*(1+l-k))/(g*q)))


def dual(F,h,q):
    # Bisection gives a convenient witness. Validity of the upper bound
    # does not require optimal choice of g or convergence of this search.
    lo,hi=0.,100.
    for _ in range(65):
        g=(lo+hi)/2
        A,B=[2*w*w/np.hypot(g,2*w) for w in (1-F,F)]
        if h*A+(q-h)*B>q*F-h:
            lo=g
        else:
            hi=g
    return dict(price=hi,upper=analytic(F,h,q,hi))


def optimize(F,h,q,known_rate=None):
    """Maximize conditional accuracy at exact q, given F and f<=h.
    A larger answer rate can be independently thinned. SOC bounds are attainable
    in the joint outcome model, with no claim of a passive circuit realization.
    """
    if not (0<h<=F<=1 and 0<q<=1):
        raise ValueError('domain')
    a,b,u,t=[cp.Variable(2,nonneg=True) for _ in range(4)]
    r=cp.Variable(nonneg=True)
    v=a+b+u
    x=cp.multiply(r,np.array([F,1-F]))-v
    con=[cp.sum(v)==1,cp.sum(a+b)==q,v[0]<=h,
         x<=u+t,-x<=u+t]
    for j in range(2):
        con.append(cp.SOC(a[j]+b[j],cp.hstack([t[j],a[j]-b[j]])))
    if known_rate is not None:
        con.append(r==known_rate)
    prob=cp.Problem(cp.Maximize(cp.sum(a)),con)
    prob.solve(solver='CLARABEL',tol_gap_abs=1.e-9,tol_gap_rel=1.e-9,tol_feas=1.e-9)
    if prob.status!='optimal' or r.value<1e-7:
        raise ValueError(prob.status)
    w=stats(*construct(a.value,b.value,u.value,x.value))
    return dict(p_max=float(prob.value/q),dual=dual(F,h,q),f=float(v.value[0]),r=float(r.value),
                a=a.value.tolist(),b=b.value.tolist(),u=u.value.tolist(),x=x.value.tolist(),
                witness=w,check=max(abs(w['F']-F),abs(w['q']-q),abs(w['p']-prob.value/q),
                                    abs(w['r']-r.value),max(0.,w['f']-h)))


def incompatible():
    """Polarization itself stores the order. Bell statistics change under reading."""
    hh,vv=np.eye(4)[[0,3]]
    phi=(hh+vv)/np.sqrt(2)
    P=np.outer(phi,phi)
    post=np.diag(np.diag(P))
    proj=np.diag([1.,1.,0.,0.])
    return dict(order_accuracy=float((hh@proj@hh+vv@(np.eye(4)-proj)@vv)/2),
                unread=float(phi@P@phi),after=float(phi@post@phi),
                commutator=float(np.linalg.norm(proj@P-P@proj,ord=2)))


def passive_erasure():
    # Two independent single photons, H and V, balanced splitter. Condition on
    # one in each output. Control transmitted and reflected assignments separately.
    h,v=np.eye(2)
    A=np.kron(h,v)/2
    B=-np.kron(v,h)/2
    target=(np.kron(h,v)-np.kron(v,h))/np.sqrt(2)
    p=np.linalg.norm(A+B)**2
    return dict(success=float(p),f=float((abs(target@A)**2+abs(target@B)**2)/p),
                F=float(abs(target@(A+B))**2/p),route_overlap=float(A@B))


def delayed_eraser():
    # HH and VV are correlated with orthogonal private marker states.
    # Measuring X on the marker and applying conditional Z makes Phi+ deterministic.
    hh,vv=np.eye(4)[[0,3]]
    amplitudes=np.stack([hh,vv],1)/np.sqrt(2)
    phi=(hh+vv)/np.sqrt(2)
    post=amplitudes@np.array([[1.,1.],[1.,-1.]])/np.sqrt(2)
    z=np.diag([1,1,-1,-1])
    return dict(before=float(np.linalg.norm(phi@amplitudes)**2),
                x_branch_probabilities=(np.linalg.norm(post,axis=0)**2).tolist(),
                feedforward=float(abs(phi@post[:,0])**2+abs(phi@z@post[:,1])**2))


def random_joint(rng,n):
    # Correctly assigned events have disjoint classical outcome supports.
    # Branch priors need not be equal. Complex phases in the inconclusives.
    worst,excess,slack=0.,0.,1.
    for _ in range(n):
        A,B=rng.normal(size=(2,2,3,4))+1j*rng.normal(size=(2,2,3,4))
        A[:,1]=0
        B[:,0]=0
        s=stats(A,B)
        slack=min(slack,fixed(s['F'],s['f'],s['r'])-s['q'])
        excess=max(excess,s['q']-upper(s['F'],s['f']))
        rho=np.outer((A+B).ravel(),(A+B).ravel().conj())
        worst=max(worst,abs(np.trace(rho[:12,:12]).real/np.trace(rho).real-s['F']))
    return dict(n=n,minimum_slack=float(slack),excess=float(excess),trace_error=float(worst))


def run():
    pub=json.loads((ROOT.parent/'m7'/'published.json').read_text())['nakav']
    rows=[]
    for name,F in zip(pub['order'],pub['fidelities']):
        rows.append(dict(target=name,reported=F,zero_error=saturate(F,.5),
                         fixed_rate_1=fixed(F,.5,1),stress=upper(F,.5,.02,.02),
                         q80=optimize(F,.5,.8),forced=optimize(F,.5,1.)))
    return dict(seed=SEED,versions=[platform.python_version(),np.__version__,cp.__version__,clarabel.__version__],
                source=pub['numerical_version'],scope='Conditional on summary values. Not experimental exclusions.',
                rows=rows,example_ref30=optimize(.838,.30,.8),simple_witness=analytic(.838,.30,.8),example_rate1=optimize(.838,.5,.8,1.),
                erasure=incompatible(),passive=passive_erasure(),delayed=delayed_eraser(),
                random=random_joint(np.random.default_rng(SEED),5000))


if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))
