"""AA: rational certificate, first-return conditioning and independent finite CTMC tails."""
from fractions import Fraction as F
from math import factorial
import numpy as np
from scipy.linalg import expm
x,p=F("0.00051824832900"),F(19,20)
w=x**99*(1-x)/2/(1-x**100)
p1=(1+x)**-99
assert p1>p+F(8,10**13)
assert F('2.7415')<w*10**326<F('2.742')
a=3*(1-x)
elo=sum(a**i/factorial(i) for i in range(21))
assert w+(1-w)/elo < 1-p
assert p1*(1-99*w/p)>p
assert p*10**326/F('2.743')>346*10**323
assert 3/w<1095*10**323
print('AA6 exact: w x 1e326 =',float(w*10**326),'T x 1e-326 =',float(3/w/10**326))
def test(n,k,allright):
    # Plan the successful windows by dynamic programming on every path,
    # conditioning on its final jump being the first report.
    c=np.array([1.7**i for i in range(k)])
    if not allright:c[-1]=c[-2]*n**2
    c=c/(2*c.sum())
    pi=np.r_[0,c]+np.r_[c,0]
    P=(np.diag(c,1)+np.diag(c,-1))/pi[:,None]
    p1=np.linalg.matrix_power(P,n)[0,k]
    assert abs(pi@P-pi).max()<1e-12
    # The number j of the first report equals the step of first entry into 0.
    pre=pi.copy()
    for j in range(n,n+12):
        dist=pre.copy()
        for step in range(n):
            dist=dist@P
            if step<n-1:dist[0]=0.
        joint=pre[k]
        succ=np.zeros(k+1);succ[k]=joint
        for step in range(n):
            succ=succ@P
            if step<n-1:succ[0]=0.
        assert dist[0]>0 and succ[0]/dist[0]>=p1-1e-10
        pre=pre@P
        pre[0]=0.
    G=np.eye(k)-P[1:,1:]
    h=np.linalg.solve(G,np.ones(k))
    assert np.allclose(np.diff(np.r_[0,h])*c,np.cumsum(pi[:0:-1])[::-1])
    bound=1/(c[0]*(1-1/min(c[1:]/c[:-1])))
    assert h[-1]<bound+1e-9
    # Competing first-entry criterion including paths starting at state 0.
    J=P.copy();J[:,0]=0.
    for t in (.4,5,50):
        exact=pi@expm(t*(J-np.eye(k+1)))@np.ones(k+1)
        assert exact<=pi[0]+(1-pi[0])*np.exp(-t/bound)+1e-11
for n in range(2,12):
    for k in range(n,1,-2):test(n,k,k==n)
print('AA3-AA4: 30 finite chains, 360 first-report tests, 90 survival tests passed.')
