"""Open, deterministic rehearsal. Never reads the held-out challenge."""
import csv
import json
import platform
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
import challenge as c
import witness as w


def run():
    rng=np.random.default_rng(132840)
    labels=''.join(rng.choice(['A','B'],w.N))
    key=dict(labels=labels,seed=f'{132841:x}',numpy=np.__version__)
    result=dict(python=platform.python_version(),numpy=np.__version__,
                label_seed=132840,draw_seed=132841)
    with TemporaryDirectory() as d:
        root=Path(d)
        pub,priv=root/'pub',root/'priv'
        pub.mkdir()
        priv.mkdir()
        for name,data in c.build(key).items():
            ((pub if name in c.PUBLIC else priv)/name).write_bytes(data)
        # A deliberately simple log-only rule based on the centered Y contrast.
        with (pub/'calibration.csv').open() as f:
            rows=list(csv.DictReader(f))
        guesses=[['panel','guess']]
        for panel in c.IDS:
            v=sum((-1)**int(r['history'])*int(r['direction'])*(2*int(r['logged'])-1)
                  *(int(r['plus'])-int(r['minus'])) for r in rows
                  if r['panel']==panel and r['basis']=='Y')
            guesses.append([panel,'A' if v>=2*w.Y*c.SHOTS else 'B'])
        first=root/'first.csv'
        first.write_bytes(c.encode(guesses))
        second=root/'second.csv'
        second.write_bytes(c.classify(pub,priv/'monitor.csv'))
        truth=c.verify(pub,priv)
        result['log_only']=c.score(truth,first)
        result['independent_monitor']=c.score(truth,second)
    return result


if __name__=='__main__':
    print(json.dumps(dict(witness=w.report(),rehearsal=run()),indent=2))
