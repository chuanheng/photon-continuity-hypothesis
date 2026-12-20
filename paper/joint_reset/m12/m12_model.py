"""M12: preregistered joint-reset protocol stress tests. Synthetic only."""
import json,math,platform
import numpy as np
SEED=180001

def hoeffding_radius(n,delta,width=1.):
    if n<=0 or not 0<delta<1 or width<=0: raise ValueError('domain')
    return width*math.sqrt(math.log(2/delta)/(2*n))
def q1_randomization(rng,n=20000):
    drift=.04*np.sin(2*np.pi*np.arange(n)/1500); order=rng.integers(0,2,n); y=(order ^ (rng.random(n)<(.1+drift))).astype(int)
    return {'n':n,'order_rate':float(order.mean()),'response_rate':float(y.mean()),'drift_removed':float(abs(np.corrcoef(order,y)[0,1]))}
def q2_blind_score(rng,n=10000):
    truth=rng.integers(0,2,n); pred=rng.integers(0,2,n); held=rng.permutation(n); return {'n':n,'blind_accuracy':float((pred==truth).mean()),'heldout_accuracy':float((pred[held]==truth[held]).mean())}
def q3_blank_bound(n=50000,alpha=.01):
    k=17; p=k/n; r=hoeffding_radius(n,alpha); return {'n':n,'events':k,'rate':p,'upper':p+r,'radius':r}
def q4_bypass_injection(amp,phase):
    if amp<0: raise ValueError('amp')
    return {'amp':amp,'phase':phase,'response':float(amp*amp),'quadrature':float(amp*math.cos(phase))}
def q5_crosstalk_condition(a,b):
    M=np.array([[1-a,b],[a,1-b]]); return {'determinant':float(np.linalg.det(M)),'condition':float(np.linalg.cond(M)),'invertible':bool(abs(np.linalg.det(M))>1e-8)}
def q6_power(n,gap=.05,alpha=.01):
    r=hoeffding_radius(n,alpha); return {'n':n,'gap':gap,'radius':r,'separates':bool(gap>2*r)}
def q7_sites(rng,k=4,n=2000):
    effects=rng.normal(0,.01,k); return {'sites':k,'n_each':n,'mean':float(effects.mean()),'between_sd':float(effects.std(ddof=1))}
def q8_model_distance():
    # candidate and ordinary model predictions, L1 distance after calibration
    cand=np.array([.52,.48,.10,.90]); ordinary=np.array([.50,.50,.10,.90]); return {'l1':float(abs(cand-ordinary).sum()),'tv':float(abs(cand-ordinary).sum()/2)}
def q9_stopping(rng,n=10000):
    x=rng.integers(0,2,n); cumulative=np.cumsum(x)/np.arange(1,n+1); return {'n':n,'final':float(cumulative[-1]),'max_deviation':float(np.max(abs(cumulative-.5)))}
def q10_negative_control(rng,n=20000):
    # shuttered optical input, ordinary detector dark rate
    dark=rng.random(n)<.002; return {'n':n,'dark_rate':float(dark.mean()),'upper':float(dark.mean()+hoeffding_radius(n,.01))}
def run():
    rng=np.random.default_rng(SEED);return dict(seed=SEED,versions=[platform.python_version(),np.__version__],q1=q1_randomization(rng),q2=q2_blind_score(rng),q3=[q3_blank_bound(n) for n in (1000,10000,50000)],q4=[q4_bypass_injection(a,p) for a,p in ((.1,0),(.1,math.pi/2),(.3,math.pi))],q5=[q5_crosstalk_condition(a,b) for a,b in ((.02,.01),(.1,.05),(.2,.2))],q6=[q6_power(n) for n in (1000,5000,20000)],q7=q7_sites(rng),q8=q8_model_distance(),q9=q9_stopping(rng),q10=q10_negative_control(rng))
if __name__=='__main__':print(json.dumps(run(),indent=2,allow_nan=False))
