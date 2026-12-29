"""M41. Exclusive two-body kinematics, hbar=c=1. Synthetic eV units."""
from math import sin,cos,sqrt,pi
from itertools import product
import json
import numpy as np

def threshold(R,U):
    if not R>0 or not U>0:
        raise ValueError
    return U*(1+U/(2*R))

def energy(R,U,detuning,theta):
    E=threshold(R,U)+detuning
    if E<=0 or detuning<0 or not 0<=theta<=pi:
        raise ValueError
    return detuning/(1+2*(E/R)*sin(theta/2)**2)

def balances(helicity,n,dm):
    if helicity not in [-1,1] or type(n)!=int or n<0:
        raise ValueError
    return [list(v) for v in product([-1,1],repeat=n) if helicity-sum(v)==dm]

def defect(R,U,d,t):
    E=threshold(R,U)+d
    y=energy(R,U,d,t)
    # Energy minus recoil, evaluated without subtracting rest energies
    p2=(E-y)**2+4*E*y*sin(t/2)**2
    return E-y-U-p2/(sqrt((R+U)**2+p2)+R+U)

def fraction_floor(R,U,f):
    if not 0<=f<1:
        raise ValueError
    return threshold(R,U)*f/(1-f)

def run():
    R,U=1.e9,2.
    rng=np.random.default_rng(224100)
    cases=rng.uniform([1.,.1,0,0],[100.,5.,10.,pi],size=(1000,4))
    d=.01
    E=threshold(R,U)+d
    ks=np.array([E,0.,0.,E])
    res=np.array([d,0.,0.,d])
    # common transverse boost
    b=.6
    g=1/sqrt(1-b*b)
    boost=np.array([[g,-g*b,0,0],[-g*b,g,0,0],[0,0,1,0],[0,0,0,1]])
    return {'v16.38':dict(models=['unobservable label','one transverse remnant','independent polarization record'],observed_label_change=0.),
            'v16.39':dict(E0=threshold(R,U),recoil=U*U/(2*R),maximum_defect=float(max(abs(defect(*z)) for z in cases))),
            'v16.40':[dict(angle=t,at_line=energy(10,2,0,t),blue=energy(10,2,.1,t)) for t in [0,pi/2,pi]],
            'v16.41':dict(ratio=d/E,boost_error=float(abs(boost@res-(d/E)*(boost@ks)).max())),
            'v16.42':{str(h):{str(m):balances(h,1,m) for m in range(-2,3)} for h in [-1,1]},
            'v16.43':[dict(n=n,count=len(balances(1,n,1))) for n in range(7)],
            'v16.44':dict(required_extra_Jz=[1-1-h for h in [-1,1]],vacuum=balances(1,0,1)),
            'v16.45':[dict(f=f,minimum_detuning=fraction_floor(R,U,f)) for f in [1e-3,1e-6,1e-9]],
            'v16.46':dict(detuning_range=[-1e-6,1e-6],max_fraction=1e-6/(threshold(R,U)+1e-6),unresolved=1e-7),
            'v16.47':dict(gap_free=[energy(R,U,10.**(-j),0) for j in [3,6,9,12]],
                          ordinary_relabelled_energy=energy(R,U,d,0),identity_energy=d)}
if __name__=='__main__':
    print(json.dumps(run(),indent=2,allow_nan=False))
