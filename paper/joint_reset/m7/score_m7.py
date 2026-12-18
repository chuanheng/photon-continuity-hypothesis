"""Fixed-design prospective check. Counts never establish calibration by themselves."""
import argparse
import json
from math import log,log1p,fsum

N=4_000_000
C=.68
BET=.009
BUDGET=.0002


def score(t_pass,t_fail,d_pass,d_fail,t_miss,d_miss):
    counts=[t_pass,t_fail,d_pass,d_fail,t_miss,d_miss]
    if any(type(k)!=int or k<0 for k in counts) or sum(counts)!=N:
        raise ValueError('require all 4000000 gates, nonnegative integer counts')
    if min(t_pass+t_fail+t_miss,d_pass+d_fail+d_miss)==0:
        raise ValueError('missing setting')
    logs=[log1p(BET*(z-BUDGET)) for z in [2,-1,-2*(1+C),1+C,0,0]]
    x=fsum(n*l for n,l in zip(counts,logs))
    return dict(log_product=x,critical_strict=log(200),crosses=x>log(200),
                scope='Arithmetic only. Requires separate transfer, detector, sampling and bias validation.')


if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for key in ('t_pass','t_fail','d_pass','d_fail','t_miss','d_miss'):
        ap.add_argument(key,type=int)
    print(json.dumps(score(**vars(ap.parse_args())),indent=2))
