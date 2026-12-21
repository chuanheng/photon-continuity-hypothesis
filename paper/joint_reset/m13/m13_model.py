"""M13: minimum cross-lab data schema and failure taxonomy. Synthetic audit."""
import json,math,platform
import numpy as np
SEED=190001
FIELDS=['timestamp','setting','input_code','click_a','click_b','blank_flag','calibration_id','temperature','phase_ref','operator_hash']
def q1_schema(rng,n=1000):
    missing=rng.binomial(1,.02,(n,len(FIELDS))); rates=missing.mean(axis=0)
    return {'n':n,'fields':len(FIELDS),'max_missing':float(rates.max()),'missing_by_field':dict(zip(FIELDS,rates.tolist()))}
def q2_timebase(rng,n=5000):
    offset=rng.normal(0,2e-9,n); return {'n':n,'median_ns':float(np.median(offset)*1e9),'p99_ns':float(np.quantile(abs(offset),.99)*1e9),'max_ns':float(abs(offset).max()*1e9)}
def q3_calibration(rng,k=4):
    drift=rng.normal(0,.01,k); return {'labs':k,'mean':float(drift.mean()),'sd':float(drift.std(ddof=1)),'max':float(abs(drift).max())}
def q4_blank_pool(rng,k=4,n=2000):
    rates=rng.binomial(n,.002,k)/n; pooled=float(rates.mean()); return {'labs':k,'rates':rates.tolist(),'pooled':pooled,'between_sd':float(rates.std(ddof=1))}
def q5_drift_classification(rng,n=10000):
    t=np.arange(n); random=rng.normal(0,.003,n); signal=.02*np.sin(2*np.pi*t/2000)+random; ac=float(np.corrcoef(signal[:-1],signal[1:])[0,1]); return {'n':n,'mean':float(signal.mean()),'sd':float(signal.std()),'lag1':ac,'classification':'smooth_drift' if ac>.5 else 'uncertain'}
def q6_crosstalk_rank(eps):
    M=np.array([[1-eps,eps],[eps,1-eps]]); return {'eps':eps,'rank':int(np.linalg.matrix_rank(M)),'condition':float(np.linalg.cond(M)),'determinant':float(np.linalg.det(M))}
def q7_bypass_scan():
    phases=np.linspace(0,2*np.pi,17); amp=.04; y=amp*np.cos(phases); return {'points':len(phases),'amp':amp,'peak_to_peak':float(y.max()-y.min()),'quadrature_max':float(max(abs(y)))}
def q8_negative(rng,n=50000):
    x=rng.binomial(1,.002,n); p=x.mean(); rad=math.sqrt(math.log(200)/(2*n)); return {'n':n,'rate':float(p),'upper_99_5':float(p+rad),'radius':rad}
def q9_random_effects(rng,k=6,n=1000):
    effects=rng.normal(0,.015,k); return {'labs':k,'mean':float(effects.mean()),'tau':float(effects.std(ddof=1)),'range':float(effects.max()-effects.min())}
def q10_profile(rng,n=10000):
    candidate=.012; nuisance=rng.normal(0,.01,n); residual=candidate-nuisance.mean(); se=nuisance.std(ddof=1)/math.sqrt(n); return {'n':n,'candidate':candidate,'nuisance_mean':float(nuisance.mean()),'residual':float(residual),'se':float(se),'z':float(residual/se)}
def run():
    rng=np.random.default_rng(SEED);return dict(seed=SEED,versions=[platform.python_version(),np.__version__],q1=q1_schema(rng),q2=q2_timebase(rng),q3=q3_calibration(rng),q4=q4_blank_pool(rng),q5=q5_drift_classification(rng),q6=[q6_crosstalk_rank(e) for e in (.001,.02,.1,.2)],q7=q7_bypass_scan(),q8=q8_negative(rng),q9=q9_random_effects(rng),q10=q10_profile(rng))
if __name__=='__main__': print(json.dumps(run(),indent=2,allow_nan=False))
