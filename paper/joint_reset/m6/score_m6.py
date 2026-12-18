"""Fixed-design calculation only. The required calibration cannot be inferred from these counts."""
import json
from math import log, log1p
import argparse

N=500000


def score(n_ref,n_test,k_ref,k_test):
    for n,k in ((n_ref,k_ref),(n_test,k_test)):
        if type(n)!=int or type(k)!=int or not 0<=k<=n:
            raise ValueError('require integer all-gate counts 0 <= k <= n')
    if n_ref+n_test!=N:
        raise ValueError('use the frozen total of 500000 eligible gates')
    if not n_ref or not n_test:
        raise ValueError('both settings are required')
    value=(k_ref*log1p(.06*(.64-.0005))+k_test*log1p(.06*(-2-.0005))
           +(N-k_ref-k_test)*log1p(-.06*.0005))
    return dict(log_product=value,critical_strict=log(200),above_threshold=value>log(200),
                note='Conditional arithmetic only. Check allocation, cuts, missing gates, reference, transfer and delta independently.')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('n_ref','n_test','k_ref','k_test'):
        parser.add_argument(name,type=int)
    print(json.dumps(score(**vars(parser.parse_args())),indent=2))
