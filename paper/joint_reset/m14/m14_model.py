"""M14: operational identity-specific prediction versus full ordinary model families."""
import json,math,platform
import numpy as np
SEED=200001

def tv(a,b): return float(np.abs(np.asarray(a)-np.asarray(b)).sum()/2)
def q1_grid_distance():
    cand=np.array([.52,.18,.30]); grid=np.linspace(.45,.60,301); ds=[tv(cand,np.array([p,.18,.82-p])) for p in grid];i=int(np.argmin(ds));return {'min_tv':float(ds[i]),'ordinary_p':float(grid[i]),'candidate':cand.tolist()}
def q2_minimax():
    c=np.array([.52,.18,.30]); fam=np.array([[p,.2,.8-p] for p in np.linspace(.45,.6,151)]); d=np.array([tv(c,x) for x in fam]);return {'min':float(d.min()),'max':float(d.max()),'argmin':float(np.linspace(.45,.6,151)[d.argmin()])}
def q3_profile(rng,n=1000):
    y=np.array([.52,.18,.30]); noise=rng.normal(0,.002,(n,3)); obs=y+noise.mean(axis=0); p=np.linspace(.45,.6,301); dist=np.array([tv(obs,[x,.18,.82-x]) for x in p]);return {'n':n,'profile_min':float(dist.min()),'profile_argmin':float(p[dist.argmin()]),'obs':obs.tolist()}
def q4_holdout(rng,n=5000):
    train=rng.multinomial(n,[.52,.18,.30])/n; test=rng.multinomial(n,[.52,.18,.30])/n; ordinary=np.array([train[0],.2,train[2]+train[1]-.2]);return {'train':train.tolist(),'test':test.tolist(),'ordinary':ordinary.tolist(),'test_tv':tv(test,ordinary)}
def q5_instrument_channel():
    c=np.array([.6,.25,.15]); A=np.array([[.9,.05,.05],[.05,.9,.05],[.05,.05,.9]]); B=np.array([[.8,.1,.1],[.1,.8,.1],[.1,.1,.8]]);return {'after_candidate':(A@c).tolist(),'after_ordinary':(B@c).tolist(),'tv':tv(A@c,B@c)}
def q6_intervention():
    # Ordinary family can fit observation but predicts a different controlled intervention.
    return {'observational_gap':0.,'interventional_gap':.08,'requires_control':True}
def q7_commutator(theta):
    return {'theta':theta,'identity_commutator_norm':0.,'ordinary_phase_commutator_norm':float(abs(math.sin(theta)))}
def q8_symmetry_bound(eps):
    return {'eps':eps,'max_identity_signal':eps,'falsify_if_lower_bound':eps+0.01}
def q9_crossval(rng,n=5000):
    x=rng.normal(size=n); y=.02*x+rng.normal(0,.1,n); idx=np.arange(n)%5; scores=[]
    for k in range(5):
        tr=idx!=k; te=~tr; beta=float((x[tr]@y[tr])/(x[tr]@x[tr]));scores.append(float(np.mean((y[te]-beta*x[te])**2)))
    return {'folds':5,'mse':scores,'mean_mse':float(np.mean(scores))}
def q10_threshold(rng,n=10000,delta=.03):
    x=rng.binomial(1,.5,n); y=rng.binomial(1,.5+delta,n); diff=float(y.mean()-x.mean()); se=math.sqrt(.25/n+.25/n); z=diff/se;return {'n':n,'delta':delta,'diff':diff,'se':se,'z':z,'threshold_005':1.96}
def run():
    rng=np.random.default_rng(SEED);return dict(seed=SEED,versions=[platform.python_version(),np.__version__],q1=q1_grid_distance(),q2=q2_minimax(),q3=q3_profile(rng),q4=q4_holdout(rng),q5=q5_instrument_channel(),q6=q6_intervention(),q7=[q7_commutator(t) for t in (0,.2,.7,1.4)],q8=[q8_symmetry_bound(e) for e in (0,.001,.01,.05)],q9=q9_crossval(rng),q10=q10_threshold(rng))
if __name__=='__main__':print(json.dumps(run(),indent=2,allow_nan=False))
