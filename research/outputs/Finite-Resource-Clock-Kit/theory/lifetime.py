"""Necessary limits for one unchanged, unrefreshed generator. Floating estimates."""
from frontier import inverse, require, gap
import math as m
import argparse,json

def limits(B,n,acc,delta):
    require(m.isfinite(B) and B>=0 and type(n)==int and 1<=n<=10_000_001 and 0.5000001<=acc<=0.999999999 and 1e-150<=delta<=1e150,'domain')
    v=2*acc-1
    D=inverse(v)[0]
    k=min(n-1,B/2)
    if k==0:age=0.
    else:
        a=2*m.asin(v)/m.sqrt(k)
        age=delta*m.exp(-a)/(-m.expm1(-a))
    critical=None
    if n>=2:
        # Search the short age divided by the fixed separation.
        lo,hi=1e-15,1e6
        if gap(n-1,lo,1+lo)>v>gap(n-1,hi,1+hi):
            for _ in range(65):
                t=m.sqrt(lo*hi)
                if gap(n-1,t,1+t)>v:lo=t
                else:hi=t
            critical=hi*delta
    return dict(B=B,states=n,accuracy=acc,delta_s=delta,KL_each=D,
                count_ratio_upper=B/D if k else 0,
                angle_age_upper_s=age if B>=D else 0.,
                critical_age_unrestricted_budget_s=critical,
                note='Floating estimates only. Null when dimension search is out of range or n=1. No resets, intervention, side signals or pooled readouts.')
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--B',type=float,default=m.log(247))
    a.add_argument('--n',type=int,default=3)
    a.add_argument('--accuracy',type=float,default=.91)
    a.add_argument('--delta',type=float,default=1.9)
    p=a.parse_args()
    print(json.dumps(limits(p.B,p.n,p.accuracy,p.delta),indent=2))
