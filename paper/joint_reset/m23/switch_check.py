"""Read only the two public tables, no third-party code execution.
Antesberger, Quintino, Walther & Rozema (2023), Zenodo v1, CC BY 4.0.
https://doi.org/10.5281/zenodo.7974799
"""
import hashlib,io,json,sys,zipfile
import numpy as np
from pathlib import Path

def tables(c,p):
    if c.ndim!=2 or len(c)%4 or c.shape[1]!=17 or p.shape!=(len(c),14):
        raise ValueError('dimensions')
    if not np.array_equal(c[:,:12],p[:,:12]) or not np.isfinite(c).all() or not np.isfinite(p).all():
        raise ValueError('angles')
    a=c[:,12:]
    if np.any(a<0) or not np.array_equal(a,np.floor(a)):
        raise ValueError('counts')
    pairs=a[:,:2].reshape(-1,8)
    totals=pairs.sum(1)
    if np.any(totals==0): raise ValueError('empty group')
    prob=p[:,12:].reshape(-1,8)
    err=float(np.max(abs(pairs/totals[:,None]-prob)))
    if err>1e-12:raise ValueError('normalization')
    return dict(rows=len(c),blocks=len(totals),probabilities=prob.size,
                channels=list(map(int,a.sum(0))),coincidences=int(totals.sum()),
                first=int(totals[0]),block_min=int(totals.min()),block_max=int(totals.max()),
                zero_cells=int((pairs==0).sum()),max_error=err,
                sum_error=float(abs(prob.sum(1)-1).max()))

def inspect(path):
    content=Path(path).read_bytes()
    if hashlib.md5(content).hexdigest()!='a1610b3c1437558900c73de1f4bd6bf3':
        raise ValueError('expected Zenodo v1 zip')
    with zipfile.ZipFile(io.BytesIO(content)) as z:
        return tables(*(np.loadtxt(io.BytesIO(z.read('Higher Order Process Matrix Tomography/data/SWITCH_ProcessTomo_data_'+key+'_20220825.txt'))) for key in ('counts','probs')))
if __name__=='__main__':
    print(json.dumps(inspect(sys.argv[1]),indent=2))
