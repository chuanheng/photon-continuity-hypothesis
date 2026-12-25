"""Read Erarslan et al. DOI 10.5281/zenodo.24628624 v1. No downloads or code execution."""
import numpy as np, hashlib,sys,json,h5py
from pathlib import Path
hashes='6b313f8f4c56164b3bc9185fea97c721 85942614dea73f19e691222ad0782158 e739c16af176b1baecbaacb440b3b5c7 46bbfa02794feec03f03130098e8c99f dc61e2b9697e56345ac2b97fddf64806 3df6ead27063216554ae69433bc1caa1 8736c909b162f2615e3392595d2a46d4'.split()
def extract(root):
    files={hashlib.md5(p.read_bytes()).hexdigest():p for p in Path(root).glob('*.h5')}
    with h5py.File(files[hashes[0]]) as f:
        g=f['data']
        c=g['combination'][:]
        assert c.shape==(200,8) and np.all(np.sort(c)==np.arange(8))
        assert np.all(g['singles'][:,:,0]==15000000)
        assert np.all(np.diff(g['timestamp'][:].ravel())>0)
        r=g['coincidences'][:].astype(float)
        a=g['accidentals'][:].astype(float)
        order=np.argsort(c,axis=1)[:,:,None]
        def sort(v):return np.take_along_axis(v,order,axis=1)
        out=dict(raw=sort(r).astype(int).tolist(),minus_accidentals=sort(r-a).astype(int).tolist(),
                 order=c.astype(int).tolist(),thermal={})
    for h in hashes[1:]:
        with h5py.File(files[h]) as f:
            blocks=[]
            for i in range(1,5):
                b=f['block_%02d'%i]
                vertices=[]
                for k,mode in zip(sorted(b),['closed','open','open','closed'],strict=True):
                    assert mode in k
                    x=b[k]['commanded_voltage'][:]
                    y=b[k]['coincidence_sum_for_provisional_fit'][:]
                    assert x.shape==y.shape==(51,)
                    u,v,_=np.polyfit(x,y,2)
                    z=-v/(2*u)
                    assert u>0 and min(x)<z<max(x)
                    vertices.append(round(float(z),8))
                blocks.append(vertices)
            out['thermal'][str(f.attrs['active_measurement'])]=blocks
    return out
if __name__=='__main__':print(json.dumps(extract(sys.argv[1]),separators=(',',':')))
