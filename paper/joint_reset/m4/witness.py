"""Independent rational qubit witness and design calculations. Python 3.12."""
from fractions import Fraction as F
from itertools import product
from math import atan, degrees, comb, log, ceil, sin, radians
import json

C, S, V, W = F(399,401), F(40,401), F(264,265), F(23,265)
Y = F(10,101)
DP, TAU = F(11,2500), F(1,200)
P = (F(1,101)+DP,F(1,101))
RATE = {'A':F(1,2),'B':F(0)}
LABELS = tuple(product((-1,1),(0,1)))
N, GATES, CUT, ERROR = 64, 64, 5, F(1,1000)


def ty(m,j,i):
    return (-1)**j*(2*i-1)*Y*(1 if m=='A' else F(1,2))


def kernel(m,i,l):
    return (1-RATE[m])*int(i==l)+RATE[m]/2


def event(m,j,i):
    return (1-C)/2+C*P[j]+S*W*i*ty(m,j,i)


def contrast(m):
    return sum(event(m,0,i)-event(m,1,i) for i in (0,1))/2


def latent(m,j,basis):
    # Category order (true index, direction, logged index, success 0/1).
    values=[]
    for i in (0,1):
        for t,l in LABELS:
            plus={'Q':P[j],'X':F(1,2),'Y':F(1,2)+t*ty(m,j,i)}[basis]
            values.extend(kernel(m,i,l)*p/4 for p in (1-plus,plus))
    return values


def observed(m,j,basis):
    v=latent(m,j,basis)
    return [a+b for a,b in zip(v[:8],v[8:])]


def tail(n,k,p):
    return sum(comb(n,i)*p**i*(1-p)**(n-i) for i in range(k,n+1))


def mismatch(m):
    d=RATE[m]/2
    return d*(1-ERROR)+(1-d)*ERROR


def qualification():
    from decimal import Decimal, localcontext
    with localcontext() as ctx:
        ctx.prec=40
        def accept(p):
            return sum(comb(20000,k)*p**k*(1-p)**(20000-k) for k in range(10))
        bad=accept(Decimal('0.001'))
        good=accept(Decimal('0.0002'))
        return dict(n_per_cell=20000, max_failures=9, cell_false_accept=float(bad),
                    cell_false_reject=float(1-good), family_power_lower=float(1-8*(1-good)))


def monitor():
    # Bound conditional on independent detected events, no excess noise.
    beta=2*atan(1/23)
    gap=.90*sin(beta/2-radians(.5))
    needed=ceil(2*log(1000)/gap**2)
    return dict(phase_deg=degrees(beta),polar_deg=degrees(2*atan(1/20)),
                min_signed_mean=gap,detected_events=needed,
                optical_energy_J=needed*6.62607015e-34*299792458/1.55e-6,
                historical_USD=round(2550.53+1490+2*485,2),
                per_panel_false_A=float(tail(GATES,CUT,mismatch('B'))),
                per_panel_false_B=float(1-tail(GATES,CUT,mismatch('A'))),
                all_panels_union=float(N*max(tail(GATES,CUT,mismatch('B')),
                                              1-tail(GATES,CUT,mismatch('A')))))


def report():
    return dict(contrasts={m:[str(contrast(m)),float(contrast(m))] for m in RATE},
                determinants={m:[str(P[j]*(1-P[j])-ty(m,j,1)**2) for j in range(2)]
                              for m in RATE},
                max_difference=str(max(abs(a-b) for j,b in product((0,1),'QXY')
                                   for a,b in zip(observed('A',j,b),observed('B',j,b)))),
                upper_cut_for_two_sided_01=next(k for k in range(N+1)
                                                 if 2*tail(N,k,F(1,2))<=F(1,100)),
                monitor=monitor(),qualification=qualification())


if __name__=='__main__':
    print(json.dumps(report(),indent=2))
