"""M21. Independent fresh settings conditional on hidden history; classical deletion only."""
import csv,sys,json
import numpy as np
from math import sin,cos,log,hypot
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'m20'))
from robust import weights,rad,design
D=np.array([[1,1/3,0],[0,2/3,0],[0,0,1.]])
threshold=log(125)
seed=222100

def support(p,deg):
    if not 0<=p<=1:
        raise ValueError('setting')
    v=weights(deg)[:2]@D
    d=(1-p)*(v[1]-v[0])/2
    offset=-p+(1-p)*(1-v.mean(0))
    return offset+np.hypot(p*cos(deg*rad),abs(d)+p*sin(deg*rad))

def plan(deg=1,eps=.001,delta=.00015,stake=.16):
    if not (0<=eps<=.5 and 0<=delta<=1 and 0<stake<=.25):
        raise ValueError('parameters')
    w=weights(deg)
    score=np.r_[0.,-2.,-2.,1-w.ravel()]
    b=max(max(support(p,deg))+delta*(2*p+(1-p)*np.ptp(w))
          for p in [.5-eps,.5+eps])
    b=max(0.,float(b))+1e-12
    f=1+stake*(score-b)
    if f.min()<=0:
        raise ValueError('nonpositive factor')
    return b,np.log1p(stake*(score-b))

def audit(indices,n,**kw):
    a=np.asarray(indices)
    if type(n)!=int or n<1 or a.shape!=(n,) or a.dtype.kind not in 'iu' or a.min()<0 or a.max()>11:
        raise ValueError('incomplete')
    logs=plan(**kw)[1]
    s=np.cumsum(logs[a])
    hit=np.flatnonzero(s>=threshold)
    return dict(end=float(s[-1]),peak=float(max(0,s.max())),first=int(hit[0]+1) if len(hit) else None)

def parse(file,n):
    codes=[]
    with open(file,newline='',encoding='utf8') as f:
        rows=csv.reader(f,strict=True)
        if next(rows,None)!=['slot','basis','control','pol']:
            raise ValueError('schema')
        for i,(s,b,c,k) in enumerate(rows,1):
            if str(i)!=s or b not in ('X','Z'):
                raise ValueError('slot or basis')
            j=['C','E','N'].index(k)
            r=['+','-','?'].index(c)
            codes.append(r if b=='X' else 3+3*r+j)
    if len(codes)!=n:
        raise ValueError('locked count')
    return codes

def synthetic():
    x,z=design()
    return np.r_[x.sum(1),z.ravel()]/40000000

def run():
    rng=np.random.default_rng(seed)
    b,l=plan()
    q=synthetic()
    loss=q.copy()
    loss[0]-=.00005
    loss[2]+=.00005
    loss[4]-=.00025
    loss[10]+=.00025
    worst=np.array([max(support(p,1)) for p in np.linspace(.499,.501,201)])
    # independent numerical check via 2x2 operators at attainable tilts
    vals=[]
    for p in (.499,.501):
        for t,u in (weights(1)[:2]@D).T:
            vals.append(max(np.linalg.eigvalsh(p*np.array([[sin(h)-1,cos(h)],[cos(h),-1-sin(h)]])
                          +(1-p)*np.diag([1-t,1-u]))[-1] for h in np.linspace(-rad,rad,101)))
    ordinary=np.r_[.5,0,0,np.array([[19,9,45],[21,7,45],[2,2,0]]).ravel()/300]
    # artificial order permutations only, not a randomized physical trial
    seq=np.r_[np.full(1000,4),np.ones(1000,dtype=int)]
    hist=[audit(a,len(a)) for a in (seq,seq[::-1])]
    trials={}
    for name,prob in [('ordinary',ordinary),('splice',q),('loss',loss)]:
        paths=[audit(rng.choice(12,400000,p=prob),400000) for i in range(64)]
        trials[name]=dict(hits=sum(r['first'] is not None for r in paths),
                          mean_end=float(np.mean([r['end'] for r in paths])),
                          se=float(np.std([r['end'] for r in paths],ddof=1)/8))
    return {'38':dict(codes=parse(Path(__file__).parents[1]/'m20/fixture.csv',6),
                      coincidence_ratio=1600/21000),
            '39':dict(logs=l.tolist(),ordinary_factor=float(ordinary@np.exp(l))),
            '40':dict(operator=float(max(vals)),formula=float(worst.max())),
            '41':{str(e):plan(eps=e)[0] for e in (0,.001,.01,.05,.5)},
            '42':dict(order=hist,cut=threshold),
            '43':{str(s):float(q@plan(stake=s)[1]) for s in (.04,.08,.16,.24)},
            '44':dict(clean=float(q@l),loss=float(loss@l),X=float((l[0]-l[2])*.00005),
                      Z=float((l[4]-l[10])*.00025)),
            '45':trials,
            '46':{str(i):float(q@plan(deg=i)[1]) for i in (0,1,2,3,5,90)},
            '47':dict(blind_plus=float(l[0]),leaked_Z=float(l[4]),leaked_mean=float((l[0]+l[4])/2),
                      physical_leak=float(.5*l[0]+.5*l[3:6]@D[:,1]))}

if __name__=='__main__':
    if len(sys.argv)==1:
        out=run()
    else:
        file,n,deg,eps,delta,stake=sys.argv[1:]
        out=audit(parse(file,int(n)),int(n),deg=float(deg),eps=float(eps),
                  delta=float(delta),stake=float(stake))
    print(json.dumps(out,indent=2,allow_nan=False))
