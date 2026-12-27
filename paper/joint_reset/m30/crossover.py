"""M30. Synthetic response transfer audit, independent fixed-size cells."""
import json,sys
from math import log,sqrt,ceil,expm1,log1p
import numpy as np

# main00 main11 probe00 probe01 probe10 probe11
weights={'theta':[.5,-.5,0,-.5,.5,0],
         'diag0':[1,0,-1,0,0,0],'diag1':[0,1,0,0,0,-1],
         'interaction':[0,0,1,-1,-1,1],
         'probe_theta':[0,0,.5,-.5,.5,-.5],
         'bias':[0,0,.5,.5,-.5,-.5]}
def audit(rows,n,transfer):
    x=np.asarray(rows)
    if x.shape!=(2,6,3) or x.dtype.kind not in 'iu' or x.min()<0 or type(n)!=int or n<1 or not (x.astype(object).sum(2)==n).all() or not 0<=transfer<=1:
        raise ValueError('invalid manifest or transfer bound')
    out={}
    for key,v in weights.items():
        c=np.array(v)
        r=sqrt(float(c@c)*log(24/.001)/(2*n))
        if key=='theta':
            r+=transfer
        d=x[:,:,0]@c/n
        out[key]=np.column_stack([d+x[:,:,2]@np.minimum(c,0)/n-r,
                                  d+x[:,:,2]@np.maximum(c,0)/n+r]).tolist()
    return out

def theta(table):
    return (table[0]-table[1]+table[2]-table[3])/2

def compatible(d,b=.0,c=.0,e=1):
    # d main diagonal difference, b and c probe cross responses
    return [(d-min(1,b+e)+max(0,c-e))/2,(d-max(0,b-e)+min(1,c+e))/2]

def null_upper(n,eta):
    if type(n)!=int or n<=0 or not 0<eta<=1:
        raise ValueError
    return min(1,-expm1(log(.001/4)/n)/eta)

def cost(delta,eta,coh):
    p=delta**2 if coh else delta
    return ceil(log(.001/4)/log1p(-eta*p))

def example(n=100000000):
    return [[[k*n//1000,n-k*n//1000,0] for k in [115,90,115,105,90,90]] for _ in range(2)]

def run():
    n=100000000
    rows=example(n)
    x=[.115,.105,.09,.09]
    y=[.115,.109,.086,.09]
    full=audit(rows,n,.0002)
    rows[0][3][1]-=100000
    rows[0][3][2]+=100000
    u=np.eye(2)/2
    v=np.fliplr(u)
    rng=np.random.default_rng(223000)
    z=rng.uniform(size=(1000,4))
    ident=(z[:,0]-z[:,3])-((z[:,0]+z[:,1]-z[:,2]-z[:,3])/2)
    return {'v15.28':dict(theta=theta(x),bias=x[0]-x[3]-theta(x),
                        error=float(np.max(abs(ident-theta(z.T))))),
            'v15.29':dict(interaction=x[0]-x[1]-x[2]+x[3],reverse=x[1]-x[2]),
            'v15.30':dict(full=full,unknown=audit(rows,n,.0002)['theta']),
            'v15.31':dict(probe=x,main_A=x,main_B=y,targets=[theta(x),theta(y)]),
            'v15.32':dict(free=compatible(.025),bounded=compatible(.025,.105,.09,.004)),
            'v15.33':dict(marginal=[float(abs(u.sum(i)-v.sum(i)).sum()/2) for i in [0,1]],
                          joint=float(abs(u-v).sum()/2),even=[float(w.trace()) for w in [u,v]]),
            'v15.34':dict(p=4e-8,coherent=sqrt(4e-8),mixture=4e-8,twice=2*sqrt(4e-8)),
            'v15.35':[dict(coherent=c,n=cost(.0002,.8,c),upper=null_upper(cost(.0002,.8,c),.8)) for c in (True,False)],
            'v15.36':dict(each=ceil(log(24000)/(2*.0004**2)),total=12*ceil(log(24000)/(2*.0004**2)),
                           diagonal=full['diag0'][0],theta=full['theta'][0]),
            'v15.37':dict(no_certificate=compatible(.025),certified=full['theta'][0],
                           ordinary=[.115,.105,.09,.09])}

if __name__=='__main__':
    print(json.dumps(run() if len(sys.argv)==1 else audit(**json.loads(open(sys.argv[1]).read())),indent=2,allow_nan=False))
