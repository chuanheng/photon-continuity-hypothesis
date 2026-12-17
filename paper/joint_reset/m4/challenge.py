"""Custodian utilities. Never put the private directory inside a checkout."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import secrets
import numpy as np
from witness import N,GATES,CUT,latent,mismatch,tail,F

SHOTS = 4000
IDS = [f'R{i:02d}' for i in range(1,N+1)]
PUBLIC = ('calibration.csv','response.csv','commitment.json')


def digest(b):
    return hashlib.sha256(b).hexdigest()


def encode(rows):
    out=io.StringIO()
    csv.writer(out,lineterminator='\n').writerows(rows)
    return out.getvalue().encode('ascii')


def draw(rng,law,n):
    den=math.lcm(*(x.denominator for x in law))
    if min(law)<0 or sum(law)!=1 or den>=2**63:
        raise ValueError('invalid rational distribution')
    cuts=np.cumsum([int(x*den) for x in law])
    return np.bincount(np.searchsorted(cuts,rng.integers(0,den,n),side='right'),
                       minlength=len(law))


def build(key):
    rows=[['panel','history','basis','direction','logged','minus','plus']]
    ref=[['panel','gates','mismatches']]
    labs=key['labels']
    if len(labs)!=N or set(labs)-set('AB'):
        raise ValueError('bad key')
    streams=np.random.SeedSequence(int(key['seed'],16)).spawn(2*N)
    for idx,(panel,m) in enumerate(zip(IDS,labs)):
        rng=np.random.default_rng(streams[2*idx])
        for j in (0,1):
            for b in 'QXY':
                counts=draw(rng,latent(m,j,b),SHOTS).reshape(2,2,2,2).sum(axis=0)
                for sign,t in enumerate((-1,1)):
                    for l in (0,1):
                        rows.append([panel,j,b,t,l,*counts[sign,l]])
        p=mismatch(m)
        ref.append([panel,GATES,draw(np.random.default_rng(streams[2*idx+1]),[1-p,p],GATES)[1]])
    files={'calibration.csv':encode(rows),'monitor.csv':encode(ref),
           'response.csv':encode([['panel','guess']]+[[panel,''] for panel in IDS]),
           'reveal.json':(json.dumps(key,sort_keys=True,indent=2)+'\n').encode()}
    manifest={name:digest(data) for name,data in files.items()}
    files['commitment.json']=(json.dumps(manifest,sort_keys=True,indent=2)+'\n').encode()
    return files


def create(pub,priv):
    if pub.resolve()==priv.resolve() or pub.resolve() in priv.resolve().parents:
        raise ValueError('separate public and private directories')
    pub.mkdir(exist_ok=False)
    priv.mkdir(mode=0o700,exist_ok=False)
    key=dict(labels=''.join(secrets.choice('AB') for _ in IDS),
             seed=secrets.token_hex(32),numpy=np.__version__)
    for name,data in build(key).items():
        ((pub if name in PUBLIC else priv)/name).write_bytes(data)


def verify(pub,priv):
    key=json.loads((priv/'reveal.json').read_bytes())
    for name,data in build(key).items():
        if ((pub if name in PUBLIC else priv)/name).read_bytes()!=data:
            raise ValueError('mismatch: '+name)
    return key['labels']


def score(labels,path):
    data=path.read_bytes()
    rows=list(csv.reader(io.StringIO(data.decode('ascii'))))
    if (len(rows)!=N+1 or rows[0]!=['panel','guess'] or
        any(len(r)!=2 or r[0]!=p or r[1] not in ('A','B') for p,r in zip(IDS,rows[1:]))):
        raise ValueError('require exactly 64 ordered predictions A/B')
    k=sum(r[1]==m for r,m in zip(rows[1:],labels))
    return dict(sha256=digest(data),correct=k,
                two_sided_chance_p=float(min(1,2*tail(N,max(k,N-k),F(1,2)))))


def classify(pub,path):
    data=path.read_bytes()
    if digest(data)!=json.loads((pub/'commitment.json').read_bytes())['monitor.csv']:
        raise ValueError('monitor digest mismatch')
    rows=list(csv.reader(io.StringIO(data.decode('ascii'))))[1:]
    return encode([['panel','guess']]+[[p,'A' if int(k)>=CUT else 'B'] for p,_,k in rows])


if __name__=='__main__':
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=['create','verify','score','monitor'])
    parser.add_argument('public',type=Path)
    parser.add_argument('source',type=Path,help='private directory, or monitor CSV for monitor')
    parser.add_argument('response',nargs='?',type=Path)
    a=parser.parse_args()
    if a.action=='create':
        create(a.public,a.source)
    elif a.action=='monitor':
        with a.response.open('xb') as f:
            f.write(classify(a.public,a.source))
    else:
        truth=verify(a.public,a.source)
        print('verified' if a.action=='verify' else json.dumps(score(truth,a.response)))
