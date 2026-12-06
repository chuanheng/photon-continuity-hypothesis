"""Partial checkpoint: fail-closed uncertainty controls on synthetic data."""
import json
import numpy as np
from scipy.stats import hypergeom, t
from .drift_control import negative_control
from . import transfer_controls as x

SEED=129201


def audit_missing():
    # N missing from one cell; simple random audit without replacement.
    N,n=200,60
    grid=np.arange(N+1)
    upper=int(grid[hypergeom.pmf(0,N,grid,n)>=.05].max())
    def covers(K):
        return float(hypergeom.pmf(0,N,K,n)) if K>upper else 0.
    return dict(missing=N,audited=n,zero_positive_max=upper,
                maximum_noncoverage=max(map(covers,grid)),
                next_value_zero_probability=float(hypergeom.pmf(0,N,upper+1,n)),
                fallback_for_positive_audit=N)


def shared_error_interval():
    # Observed two-read covariance includes a bounded, signed common component.
    cross_y=.00576
    cross_x=.099
    c_lo,c_hi=-.01,.045
    a=[cross_y/(cross_x-c) for c in (c_lo,c_hi)]
    truth=.08
    witness=cross_x-cross_y/truth
    return dict(naive=cross_y/cross_x, interval=a, compatible_shared_cov=witness,
                compatible_slope=cross_y/(cross_x-witness))


def day_as_cluster():
    rng=np.random.default_rng(SEED)
    nr,nd,nb,nm=10000,8,4,6
    y=rng.normal(0,.025,(nr,nd,1,1))+rng.normal(0,.012,(nr,nd,nb,1))+rng.normal(0,.015,(nr,nd,nb,nm))
    def coverage(x):
        hw=t.ppf(.975,x.shape[1]-1)*x.std(axis=1,ddof=1)/np.sqrt(x.shape[1])
        return float((np.abs(x.mean(axis=1))<=hw).mean())
    return dict(replications=nr, days=nd, blocks_per_day=nb,gates_per_block=nm,
                coverage_block=coverage(y.mean(axis=3).reshape(nr,nd*nb)),
                coverage_day=coverage(y.mean(axis=(2,3))))


def run():
    return {m.__name__:m() for m in (audit_missing,shared_error_interval,day_as_cluster,negative_control,
        x.blind_direction,x.bidirectional_injection,x.reset_transfer_joint,x.spectral_tail_migration,
        x.cumulative_deadtime_holdout,x.supplementary_holdout)}

if __name__=='__main__':
    print(json.dumps(run(),indent=2))
