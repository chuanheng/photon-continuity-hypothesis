"""M11: operational certification of a complete reset. Synthetic audit."""
import json,math,platform
import numpy as np
SEED=170001

def td(p,q): return float(np.abs(np.asarray(p)-np.asarray(q)).sum()/2)
def q1_reset_residual(eps):
    if not 0<=eps<=1: raise ValueError('eps')
    return {'eps':eps,'distance':eps,'required_upper_bound':eps}
def q2_env_capacity(d):
    if d<1 or int(d)!=d: raise ValueError('d')
    return {'dimension':d,'capacity_bits':math.log2(d),'orthogonal_records':int(d)}
def q3_phase_twirl(n):
    phases=np.arange(n)*2*math.pi/n
    return {'n':n,'mean_exp':complex(np.exp(1j*phases).mean()).real,'offdiag_abs':float(abs(np.exp(1j*phases).mean()))}
def q4_crosstalk(a,b):
    # detector response matrix [[true0->0,true1->0],[true0->1,true1->1]]
    if not (0<=a<=1 and 0<=b<=1): raise ValueError('domain')
    M=np.array([[1-a,b],[a,1-b]])
    return {'matrix':M.tolist(),'apparent_gap':float(abs(M[0,0]-M[0,1])),'determinant':float(np.linalg.det(M))}
def q5_delayed_log(delay,n=1000):
    if delay<0: raise ValueError('delay')
    x=np.zeros(n); x[0]=1
    y=np.zeros(n); k=min(n-1,int(delay)); y[k]=1
    return {'delay':delay,'peak_index':k,'causal':bool(k>=0),'correlation':float(np.dot(x,y))}
def q6_coherent_reset(phi):
    # same populations, phase-sensitive observable distinguishes a coherent bypass
    rho=np.array([[.5,.5*np.exp(1j*phi)],[.5*np.exp(-1j*phi),.5]])
    mix=np.diag([.5,.5])
    X=np.array([[0,1],[1,0]],complex)
    return {'phi':phi,'population_tv':td(np.diag(rho).real,np.diag(mix).real),'x_difference':float(abs(np.trace(X@(rho-mix)).real))}
def q7_energy_closure(eta,delta):
    # Ordinary loss with an unmonitored heat channel. delta is calibration uncertainty.
    if not 0<=eta<=1 or delta<0: raise ValueError('domain')
    return {'eta':eta,'energy_residual':1-eta,'upper_with_calibration':1-eta+delta}
def q8_causal_kernel(tau,dt=0.01,n=1000):
    if tau<=0: raise ValueError('tau')
    times=np.arange(n)*dt; h=np.exp(-times/tau)/tau
    return {'tau':tau,'integral':float(h.sum()*dt),'mean_time':float((times*h).sum()*dt/(h.sum()*dt))}
def q9_basis_blindness(angle):
    # detector measures Z, a coherent bypass in X is invisible in Z populations
    v=np.array([math.cos(angle/2),math.sin(angle/2)],complex); z=np.array([1.,0.],complex)
    return {'angle':angle,'z_probability':float(abs(np.vdot(z,v))**2),'x_coherence':float(abs(2*v[0].conj()*v[1]))}
def q10_power(rng,n=2000,delta=.05,alpha=.01):
    # two-sided normal approximation for a preregistered Bernoulli gap
    if not 0<delta<1: raise ValueError('delta')
    p0=.5; p1=p0+delta; z=2.5758293035489
    se=math.sqrt(2*p0*(1-p0)/n)
    power=float(1-.5*(1+math.erf((z*se-delta)/(math.sqrt(2)*se))))
    x=rng.binomial(n,p1,10000)/n
    empirical=float(np.mean(x-p0>z*se))
    return {'n':n,'delta':delta,'alpha':alpha,'normal_power':power,'mc_power':empirical,'seed':SEED}
def run():
    rng=np.random.default_rng(SEED)
    return dict(seed=SEED,versions=[platform.python_version(),np.__version__],
      q1=[q1_reset_residual(e) for e in (0,.001,.01,.05,.2)],
      q2=[q2_env_capacity(d) for d in (1,2,4,8,16)],
      q3=[q3_phase_twirl(n) for n in (2,4,8,16,64)],
      q4=[q4_crosstalk(a,b) for a,b in ((.02,.01),(.1,.05),(.2,.2))],
      q5=[q5_delayed_log(d) for d in (0,1,10,100)],
      q6=[q6_coherent_reset(p) for p in (0,math.pi/4,math.pi/2)],
      q7=[q7_energy_closure(e,d) for e,d in ((.2,.01),(.8,.02),(.95,.05))],
      q8=[q8_causal_kernel(t) for t in (.02,.1,.5)],
      q9=[q9_basis_blindness(a) for a in (0,math.pi/4,math.pi/2)],
      q10=[q10_power(rng,n=n,delta=.05) for n in (500,1000,2000,5000)])
if __name__=='__main__': print(json.dumps(run(),indent=2,allow_nan=False))
