"""Calibration bridge. Probe differences are R0 - R1 - S0 + S1 per order."""
import json,sys,itertools
from math import sqrt,log,ceil
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'m27'))
from sham import audit,obs,table
seed=222800
pauli=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
I=np.eye(2)
six=np.array([(I+sign*P)/2 for P in pauli for sign in (1,-1)])
def norm(G):
    return float(max(abs(np.linalg.eigvalsh(G))))
def meas(G):
    return np.trace(six@G,axis1=1,axis2=2).real
def cost(n,m):
    if type(n)!=int or n<=0 or m not in (1,6):raise ValueError('plan')
    return sqrt(2*log(4*m/.001)/n)
def budget(counts,n,extra):
    # order x probe x condition x [yes, known non-target, unknown]
    t=np.asarray(counts)
    if (t.ndim!=4 or t.shape[0]!=2 or t.shape[2:]!=(4,3) or t.dtype.kind not in 'iu'
        or type(n)!=int or not 0<n<=10**12 or t.min()<0 or t.max()>n or
        (t.sum(3)!=n).any() or not 0<=extra<=4):
        raise ValueError('roster or external allowance')
    m=t.shape[1]
    radius=cost(n,m)
    sign=np.array([1,-1,-1,1])
    a=t[:,:,:,0].astype(float)@sign/n
    lo=a-t[:,:,:,2]@(sign<0).astype(float)/n
    hi=a+t[:,:,:,2]@(sign>0).astype(float)/n
    peak=float(np.maximum(abs(lo),abs(hi)).max())
    rho=sqrt(3 if m==6 else 1)*(peak+radius)+extra
    return dict(radius=radius,peak=peak,rho=min(2.,rho))
def combined(counts,n,extra,main,main_n):
    c=budget(counts,n,extra)
    return dict(calibration=c,readout=audit(main,main_n,c['rho']))
def need(m,target=.0006,extra=0):
    if m not in (1,6) or target<=extra:raise ValueError('floor')
    n=ceil(2*(3 if m==6 else 1)*log(4*m/.001)/(target-extra)**2)
    return dict(each=n,total=n*8*m)
def zeros(n,m):
    t=np.zeros((2,m,4,3),int)
    t[:,:,:,0]=n//10
    t[:,:,:,1]=n-n//10
    return t
def run():
    # all four effects valid, histories have opposite preparation bias
    R0=.11*I+.004*pauli[0]
    R1=.09*I-.002*pauli[0]
    S0=.11*I+.001*pauli[0]
    S1=.09*I-.001*pauli[0]
    A=R0-R1
    B=S0-S1
    P,Q,U=six[0],I/2,I/2
    tr=lambda E,x:float(np.trace(E@x).real)
    data=tr(R0,P)-tr(R1,Q)-tr(B,U)
    theta=tr((R0+R1)/2,P-Q)
    bar=(P+Q)/2
    direction=pauli.sum(0)*.001
    rng=np.random.default_rng(seed)
    v=rng.normal(size=(5000,4))
    ratios=(abs(v[:,0])+np.linalg.norm(v[:,1:],axis=1))/(abs(v[:,0])+abs(v[:,1:]).max(1))
    n=2000000
    t=zeros(n,6)
    missing=t.copy()
    missing[0,0,0,1]-=1000
    missing[0,0,0,2]+=1000
    # hidden mode amplitude, one active R effect has off-diagonal coupling
    p=1e-6
    h=np.array([sqrt(1-p),0,sqrt(p)])
    E=np.eye(3)/2
    E[0,2]=E[2,0]=.5
    example=table(obs(.0082,.004,.002))
    simple=zeros(100000000,1)
    return {'v15.08':dict(corrected=data,theta=theta,direct=data-theta,
                       derived=tr(A-B,bar)+tr(B,bar-U)),
            'v15.09':dict(six=meas(direction).tolist(),norm=norm(direction),max_ratio=float(ratios.max())),
            'v15.10':dict(probe=meas(A-B).tolist(),Z_only=float(abs(meas(A-B)[4:]).max()),norm=norm(A-B)),
            'v15.11':dict(distance=norm(bar-U),mismatch=tr(B,bar-U),span=float(np.ptp(np.linalg.eigvalsh(B)))),
            'v15.12':dict(clean=budget(t,n,0),missing=budget(missing,n,0)),
            'v15.13':dict(six=need(6),matched=need(1),six_with_floor=need(6,extra=.0002),matched_with_floor=need(1,extra=.0002)),
            'v15.14':dict(projection=norm(E[:2,:2]-I/2),coherent=float(h@E@h-.5),incoherent=float(np.diag(E)@(h*h)-.5),limit=4*sqrt(p)),
            'v15.15':dict(matched=tr(A-B,U),actual=tr(A-B,bar),total=data-theta,blind_alternative=tr(A-B,P)),
            'v15.16':dict(ideal=combined(simple,100000000,0,example,n),with_floor=combined(simple,100000000,.0002,example,n)),
            'v15.17':dict(unseen=sum([.001]*4),probe_value=0.,main=[.101,.099,.099,.101],
                          hidden_signed=float(np.array([.101,.099,.099,.101])@[1,-1,-1,1]))}
if __name__=='__main__':
    print(json.dumps(run() if len(sys.argv)==1 else combined(**json.loads(Path(sys.argv[1]).read_text())),indent=2,allow_nan=False))
