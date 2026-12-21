"""Independent, standard-library-only scorer for frozen six-state counts."""
import json, math, sys

def review(data):
    ans={}
    for site in ('A','B'):
        spec=data[site]
        n=spec['n']
        if type(n)!=int or n<=0: raise ValueError('n')
        bins=spec['counts']
        if set(bins)!=set('X+ X- Y+ Y- Z+ Z-'.split()): raise ValueError('preparation')
        if any(len(v)!=3 or any(type(x)!=int or x<0 for x in v) for v in bins.values()):
            raise ValueError('counts')
        c,e,r=map(sum,zip(*bins.values()))
        if c+e+r!=n: raise ValueError('missing trial')
        b,d=spec['b'],spec['tv']
        if not (0<=b<=1 and 0<=d<=1): raise ValueError('budget')
        h=math.sqrt(math.log(1000)/(2*n))+d
        qu=min(1,1-r/n+h)
        ql=max(0,1-r/n-h)
        wl=(c-2*e)/n-3*h
        wu=(c-2*e)/n+3*h
        z=min(b,qu/2)
        ans[site]=dict(shortfall=.15*ql-wu,
                       distance_lower=max(0,wl-2*math.sqrt(z*(qu-z)))/3)
    return ans

if __name__=='__main__':
    with open(sys.argv[1]) as f:
        print(json.dumps(review(json.load(f)),indent=2))
