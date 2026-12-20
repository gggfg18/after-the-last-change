"""P2 to P5. Checks on finite subcases, independent of the proof of the limit."""
from math import exp,log,log1p,expm1,comb,ceil
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import expm_multiply
for k in [1,2,6,12]:
    m=300
    x=np.arange(m+1,dtype=float)
    down=x.copy()
    up=x+k
    up[-1]=0
    Q=diags([down[1:],-down-up,up[:-1]],[-1,0,1],format='csr')
    for n in (0,2,6):
        row=np.zeros(m+1);row[n]=1
        for tau in (.075,.35,1.35):
            law=expm_multiply(tau*Q.T,row)
            assert abs(law.sum()-1)<1e-11
            mu=n+k*tau
            assert abs(law@x-mu)<1e-9
            assert abs(law@((x-mu)**2)-(2*n*tau+k*tau*(1+tau)))<1e-7
            for w in [.85,.98,1,1.04]:
                D=1-tau*(w-1)
                pred=(1+(w-1)/D)**n/D**k
                assert abs(law@(w**x)-pred)<1e-9
    assert sum(comb(n+k-1,k-1) for n in range(m+1))==comb(m+k,k)
    assert all(comb(n+k-1,k-1)*(n+k)==comb(n+k,k-1)*(n+1) for n in range(m))
for a in [1.05,1.25,2,3,5,10]:
    x=2*log(a)/(a*a-1);y=x*a*a
    J=x-1-log(x)
    assert abs(y-1-log(y)-J)<1e-13
    for z in [x,y]:
        theta=1-1/z
        assert abs(theta*z+log1p(-theta)-J)<1e-12
        assert theta*(z-1)>0
        for r in np.linspace(0.,1.,101):
            f=-log1p(-r*theta)+(1-r)*theta/(1-r*theta)
            assert f<=-log1p(-theta)+1e-12
            t=1.e6
            v=expm1(theta/t)
            D=1-r*t*v
            assert D>0 and abs(-log(D)+(1-r)*t*log1p(v/D)-f)<1.e-3
    print('a',a,'K*',1/J,'exponent at half capacity',1-.5*J/J)
print("Checked conditional generating functions, moments, layer counts, two tails.")
