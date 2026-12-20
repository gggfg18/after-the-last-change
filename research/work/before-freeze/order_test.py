"""BF23–32: forward probability flow, compared with exact backward recursion in the exhibit."""
import numpy as np
from math import comb
from numpy.testing import assert_allclose as close
from fractions import Fraction as F
def evolve(n,p):
    a=np.zeros(n+1);a[n//2]=1
    for k in range(n,2,-1):
        i=np.arange(k+1)
        probs=np.where(2*i>k,p,np.where(2*i==k,.5,1-p))
        probs[0]=0;probs[-1]=1
        a=a[1:]*probs[1:]+a[:-1]*(1-probs[:-1])
    close(a.sum(),1,atol=1e-11)
    return a[1]
for k in (4,10,256,1024,2048):
    close(evolve(k,.5),comb(k-2,k//2-1)/2**(k-2),atol=1e-13)
    print("K=%d pct fair=%.5f  feedback.55=%.5f"%(k,100*evolve(k,.5),100*evolve(k,.55)))
assert '%.2f'%(100*evolve(2048,.5))=='1.76'
for p in (F(101,200), F(11,20), F(4,5)):
    q=1-p
    z=(p-q)/(2*p)
    def pi(i):return z if i==0 else z*(q/p)**(abs(i)-1)/(2*p)
    assert z+2*pi(1)/(1-q/p)==1
    assert z+2*pi(2)/(1-(q/p)**2)==F(1,2)
    for i in range(1,70):
        assert pi(i)*p==pi(i-1)*(q if i>1 else F(1,2))
    assert 2*pi(0)==(2*p-1)/p
# Exact level distributions for independent linear chains and independent ordering.
for theta in (F(1,5),F(1,2),F(4,5)):
    def prob(n,x):return comb(n,x)*theta**x*(1-theta)**(n-x)
    for k in (1,5,15,41):
        for i in range(k):
            assert prob(k,i+1)*F(i+1,k)+prob(k,i)*F(k-i,k)==prob(k-1,i)
print("BF23-32: finite race forward law, binomial anti-concentration, stationary parity and level projection exact tests passed.")
