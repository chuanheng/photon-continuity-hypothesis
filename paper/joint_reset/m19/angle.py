"""M19 interim. Keep the six-state Z joint table. X denotes a control score."""
import json
from pathlib import Path
import numpy as np
from math import sqrt, cos, sin, log, pi, asin, degrees
from scipy.optimize import brentq
seed = 221900
a,b=np.array([.2,.2,.6])/2,np.array([.24,.16,.6])/2
G=np.array([[1,-.5,0],[0,1.5,0],[0,0,1.]])
tau=np.sqrt(b/a)
rad=pi/180

def fixed(a,b):
    return float(np.hypot(2*np.sqrt(a*b).sum(),(a-b).sum()))

def drifting(a,b,angle):
    if not 0<=angle<=pi/2 or np.any(a<0) or np.any(b<0):
        raise ValueError("domain")
    t=a+b
    z=abs(a-b)
    return float(np.where(z<=t*sin(angle),t,2*np.sqrt(a*b)*cos(angle)+z*sin(angle)).sum())

def slopes(angle):
    # supporting line for each sector at the M16 design
    active=abs(a-b)>(a+b)*sin(angle)
    side=np.sign(a-b)*sin(angle)
    return np.stack([np.where(active,cos(angle)*tau+side,1),
                     np.where(active,cos(angle)/tau-side,1)])@G

def sample():
    return json.loads((Path(__file__).resolve().parent.parent/'m17/results.json').read_text())['07']['sample']

def observed(table,mode,angle=0,delta=.00015):
    z,x=np.array(table['z']),np.array(table['x'])
    if z.shape!=(2,3) or x.shape!=(2,) or z.sum()!=x.sum() or x.sum()<=0 or not 0<=delta<=1:
        raise ValueError('totals')
    if any(v.dtype.kind not in 'iu' or v.min()<0 for v in (z,x)):
        raise ValueError('counts')
    n=int(x.sum())
    if mode not in ('fixed','drift') or not 0<=angle<=pi/2:
        raise ValueError('choice')
    w=slopes(0 if mode=='fixed' else angle)
    k=4 if mode=='fixed' else 2
    h=sqrt(log(k/.008)/(2*n))+delta
    proj=(z*w).sum()/n+np.ptp(w)*h
    imbalance=abs(int(z[0].sum())-int(z[1].sum()))/n+2*h
    upper=np.hypot(proj,imbalance) if mode=='fixed' else proj
    low=(int(x[0])-int(x[1]))/n-2*h
    return dict(x_low=float(low),upper=float(upper),margin=float(low-upper))

def power():
    # Design only. One Z setting of n trials and one X setting of n.
    rng=np.random.default_rng(seed+1)
    design=np.stack([a,b])@np.linalg.inv(G).T
    out={}
    w=slopes(rad)
    for n in (10000000,20000000,40000000):
        h=sqrt(log(2/.008)/(2*n))+.00015
        rates=[]
        for x in (drifting(a,b,rad),.9999,.9996):
            z=rng.multinomial(n,design.ravel(),size=10000)
            xs=2*rng.binomial(n,(1+x)/2,size=10000)/n-1
            gaps=xs-z@w.ravel()/n-(2+np.ptp(w))*h
            rates.append(int((gaps>0).sum()))
        out[str(n)]=rates
    return out

def external():
    data=json.loads(Path(__file__).with_name("table.json").read_text())
    eta=np.array(data["efficiency"])
    f=np.array(data["fidelity"])
    eye=np.eye(2)
    x,y,z=np.array([[[0,1],[1,0]],[[0,-1j],[1j,0]],[[1,0],[0,-1]]])
    rho=[(eye+s)/2 for s in (z,-z,x,y)]
    q=eta[:2].mean()
    eff=q*eye+(eta[0]-q)*z+(eta[2]-q)*x+(eta[3]-q)*y
    M=sum(np.kron(r.T,eye-r) for r in rho)
    val=np.linalg.eigvalsh(M)
    gap=val[1]
    # e_total >= 2 gap (q-F) for ideal pure inputs, normalized Choi
    def loss(u):
        return np.sin(np.minimum(pi/2,np.arcsin(np.sqrt(1-f))+asin(sqrt(u))))**2
    def witness(u):
        return q-sqrt(u)-(eta@loss(u)+4*sqrt(u))/gap
    W=witness(0)
    roots_only=brentq(lambda u:q-eta@loss(u)/gap,0,.5)
    plus=(eye+x)/2
    controls=[plus,eye/2]
    residual=[abs(np.kron(c,eff).reshape(2,2,2,2).trace(axis1=0,axis2=2)-eff).max()
              for c in controls]
    readout=[[float(np.trace(c@p).real) for p in (plus,eye-plus)] for c in controls]
    # Worst W=-1 in an unrestricted orthogonal time sector.
    return {
      '23':dict(q=q,eigen=np.linalg.eigvalsh(eff).tolist(),
                opposite=(2*q-eta[2:]).tolist(),
                fit=max(abs(np.trace(r@eff).real-u) for r,u in zip(rho,eta))),
      '24':dict(spectrum=val.tolist(),loss=eta@(1-f),conditional_W=W,
                EB_floor=q*gap),
      '25':dict(ideal_probe_sensitivity={str(u):witness(u) for u in (0,.001,.01,.03)},
                zero=brentq(witness,0,.5),reference_only=roots_only),
      '26':dict(mixture=.97*W-.03,zero=W/(1+W),coherent_norm=sqrt(.03),coherent_floor=W-2*sqrt(.03)),
      '27':dict(control_plus=readout[0],control_dephased=readout[1],
                trace_residual=max(residual),
                min_valid_fraction=.9999)}

def run():
    rng=np.random.default_rng(seed)
    T=sample()
    # arbitrary mixtures of ordinary pure control states, angle correlated with each component
    z=rng.uniform(-1,1,(2000,3,7))
    w=rng.dirichlet(np.ones(21),size=2000).reshape(z.shape)
    ang=rng.uniform(-rad,rad,z.shape)
    L=(w*(1+z)/2).sum(2)
    R=(w*(1-z)/2).sum(2)
    vis=(w*(np.sqrt(1-z*z)*np.cos(ang)+z*np.sin(ang))).sum((1,2))
    hull=np.array([drifting(l,r,rad) for l,r in zip(L,R)])
    weights=slopes(rad)@np.linalg.inv(G)
    line=(L*weights[0]+R*weights[1]).sum(1)
    # Saturate the curved/flat envelope by using at most two control states per sector
    check=[]
    for angle in np.linspace(0,.2,501):
        resp=0
        for l,r in zip(a,b):
            u=(l-r)/(l+r)
            if abs(u)>sin(angle):
                terms=[(1,u,np.sign(u)*angle)]
            elif angle:
                f=(1+u/sin(angle))/2
                terms=[(f,sin(angle),angle),(1-f,-sin(angle),-angle)]
            else:
                terms=[(1,0,0)]
            resp+=(l+r)*sum(c*(sqrt(1-v*v)*cos(d)+v*sin(d)) for c,v,d in terms)
        check.append(abs(resp-drifting(a,b,angle)))
    return {
        '18':dict(fixed_max=fixed(a,b),tilted_1deg=fixed(a,b)*cos(rad),
                  example_unbalanced=fixed(np.array([.8]),np.array([.2]))),
        '19':observed(T,'fixed'),
        '20':dict(maximum={str(d):drifting(a,b,d*rad) for d in (0,1,3,5,7)},
                  min_deg=degrees(brentq(lambda x:drifting(a,b,x)-.9999,0,.2)),
                  min_mixture_slack=float(min(hull-vis)),saturation_error=float(max(check))),
        '21':dict(one_degree=observed(T,'drift',rad),two_degrees=observed(T,'drift',2*rad),
                  min_line_slack=float(min(line-hull)),weights=slopes(rad).tolist()),'22':power(),**external()}

if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))
