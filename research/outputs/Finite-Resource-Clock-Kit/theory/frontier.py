"""Finite-resource endpoint clock calculator. Python >=3.10 standard library only.
Numerical values for exploration. Separate certificates check close decisions.
"""
import math as M
import argparse,json
from quantile import lower as quantile_lower

def require(ok,msg):
    if not ok: raise ValueError(msg)

def parameters(s,l):
    require(M.isfinite(s) and M.isfinite(l) and 1e-200<=s<l<=1e200,'numeric time domain 1e-200 <= s < l <= 1e200')
    x=M.log1p((l-s)/s)
    require(M.isfinite(x) and 1e-7<x<100,'outside supported floating-point ratio range')
    return x,x/(l-s)

def poisson_cdf(k,x):
    """P[Poisson(x)<=k]. Evaluate toward the short tail from the boundary."""
    if x==0:return 1.
    def pm(j):return M.exp(j*M.log(x)-x-M.lgamma(j+1))
    if x>k:
        z=term=pm(k)
        for i in range(k,0,-1):
            term*=i/x
            z+=term
            if term<=z*1e-16:break
        return min(z,1.)
    z=term=pm(k+1)
    j=k+1
    while term>z*1e-16:
        j+=1
        term*=x/j
        z+=term
    return max(0.,1-z)

def gap(m,s,l):
    """Optimal TV supremum for m+1 reversible states, arbitrary finite cost."""
    x,rate=parameters(s,l)
    require(type(m)==int and 0<=m<=10**7,'integer shape 0..10^7 required')
    if not m:return 0.
    a=m*x/M.expm1(x)
    return max(0.,min(1.,poisson_cdf(m-1,a)-poisson_cdf(m-1,a+m*x)))

def min_states(s,l,accuracy):
    require(.5<=accuracy<1,'accuracy in [0.5,1) required')
    if accuracy==.5:return 1
    target=2*accuracy-1
    def passes(m):
        v=gap(m,s,l)
        if abs(v-target)<=max(2e-12,m*2e-14):
            raise ArithmeticError('near open ceiling, rerun with a validated high-precision comparison')
        return v>target
    a,b=0,1
    while not passes(b):
        if b==10**7:raise ArithmeticError('more than 10^7 stages required; use asymptotic bounds')
        a,b=b,min(10**7,b*2)
    while a+1<b:
        k=(a+b)//2
        if passes(k):b=k
        else:a=k
    return b+1

def binary(t):
    """For the optimal binary KL problem return (v, cost, p, q)."""
    if t==0:return 0.,0.,.5,.5
    if t<1e-4:
        q=.5-t/12+t**3/720
        v=t*q*(1-q)
        return v,t*t/8-t**4/192,q+v,q
    y=M.exp(-t); den=-M.expm1(-t)
    q=1/t-y/den
    p=(1-t*y/den)/den
    v=t*q*(1-q)
    cost=M.log(t/den)-t*y*(t-den)/(den*den)
    return v,cost,p,q

def inverse(v):
    """Least D_bin at a fixed gap, optimum initial and equilibrium probabilities."""
    require(0<=v<1,'binary gap outside [0,1)')
    if v==0:return 0.,.5,.5
    if v>.98:return -M.log1p(-v),1.,1-v # feasible endpoint, optimal to displayed precision
    lo,hi=0.,max(4.,2/(1-v))
    for _ in range(95):
        t=(lo+hi)/2
        if binary(t)[0]<v:lo=t
        else:hi=t
    _,b,p,q=binary(hi)
    return b,p,q

def gini_cost(w):
    """Convex conjugate of log(sinh(u)/u), for 0<=w<1."""
    require(0<=w<1,'normalized gap must be below one')
    if w<1e-5:return 1.5*w*w+0.45*w**4
    if w>.98:return M.log(2/(1-w))-1
    lo,hi=0.,2/(1-w)
    for _ in range(80):
        u=(lo+hi)/2
        v=1/M.tanh(u)-1/u if u>.001 else u*(1/3-u*u/45+2*u**4/945)
        if v<w:lo=u
        else:hi=u
    return (w-1)*u+M.log(2*u)-M.log(-M.expm1(-2*u))

def common_bounds(s,l,v):
    x,_=parameters(s,l)
    h=M.expm1(x)-x
    c=x+M.expm1(-x)
    if x<.001:
        h=x*x*(.5+x*(1/6+x*(1/24+x/120)))
        c=x*x*(.5+x*(-1/6+x*(1/24-x/120)))
    gamma=(2*M.asin(v)/x)**2
    KL=inverse(v)[0]
    short=KL/h
    # Integral of sqrt(max_rate*t)/t and a time-rescaled entropy bound.
    maxrate=max((M.asin(v)/(M.sqrt(s)*M.expm1(x/2)))**2,short/s)
    return dict(lower_B_any_n=max(KL+2*short,2*gamma),lower_expected_jumps_to_short=short,
        lower_expected_jumps_to_long=max(gamma,KL/c),lower_max_exit_per_s=maxrate)

def finite_cost(n,s,l,accuracy):
    x,r=parameters(s,l)
    require(type(n)==int and 1<=n<=10**7+1,'state count out of range')
    require(.5<=accuracy<1,'require 0.5<=accuracy<1')
    v=2*accuracy-1
    if v==0:return {'necessary_B':0,'sufficient_B':0,'possible':True}
    m=n-1; V=gap(m,s,l)
    if abs(v-V)<max(2e-12,m*2e-14):raise ArithmeticError('too close to ceiling')
    if V<v:return {'possible':False,'supremum':(1+V)/2}
    if n==2:
        B,p,q=inverse(v/V)
        return dict(possible=True,necessary_B=B,sufficient_B=B,mu=[p,1-p],pi=[q,1-q],
                    rate_01=r*(1-q),rate_10=r*q)
    # Upper certificate by a reversible biased path. Coupling loss first-order in reverse rate.
    rate=m*r
    eps=min(.5,(V-v)/(2*m*x*(1+2/M.expm1(x))))
    b=-m*M.log(eps)+M.log1p(-eps**(m+1))-M.log1p(-eps)
    low=max(common_bounds(s,l,v)['lower_B_any_n'],gini_cost(v/V))
    if n<=128:low=max(low,quantile_lower(n,v/V))
    return dict(possible=True,necessary_B=low,sufficient_B=b,up_rate=rate,down_rate=rate*eps,
                initial='state 0',decoder='last state means long',open_supremum=(1+V)/2,
                guaranteed_accuracy_by_coupling=(1+V-rate*eps*(s+l))/2)

def copy_design(s,l,acc):
    """Reversible count of independent symmetric bits. Conservative Hoeffding size."""
    x,r=parameters(s,l)
    require(.5<acc<1,'require 0.5<accuracy<1')
    d=M.exp(-x/M.expm1(x))*(-M.expm1(-x))
    m=M.ceil(8*M.log(1/(1-acc))/d**2)
    ps=-M.expm1(-r*s)/2; pl=-M.expm1(-r*l)/2
    return dict(bits=m,states=m+1,each_flip_rate=r/2,threshold_long_from_count=M.ceil(m*(ps+pl)/2),
                maximum_exit_rate=m*r/2,expected_jumps_equal_priors=m*x*(1+2/M.expm1(x))/4,
                sufficient_B=m*M.log(2),accuracy_lower=1-M.exp(-m*d**2/8))

def report(s,l,acc,temperature=300.0):
    x,r=parameters(s,l)
    require(0<temperature<1e9 and .5<acc<1,'0<T<1e9, .5<accuracy<1')
    n=min_states(s,l,acc)
    v=2*acc-1
    bounds=common_bounds(s,l,v)
    return dict(short_s=s,long_s=l,target=acc,temperature_K=temperature,
       unlimited_initial_budget_minimum_states=n,
       preceding_ceiling=.5+.5*gap(n-2,s,l),open_ceiling=.5+.5*gap(n-1,s,l),
       **bounds,lower_initial_excess_J=bounds['lower_B_any_n']*1.380649e-23*temperature,
       lower_B_for_minimum_n_and_example=finite_cost(n,s,l,acc),
       other_construction=copy_design(s,l,acc),
       warning='Floating-point design aid; B in kBT. No preparation or hardware power claim.')
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    for key,default in [('short',.1),('long',2.),('target',.91),('temp',300.)]:
        a.add_argument('--'+key,type=float,default=default)
    p=a.parse_args()
    try:print(json.dumps(report(p.short,p.long,p.target,p.temp),indent=2,allow_nan=False))
    except (ValueError,ArithmeticError) as e:a.error(str(e))
