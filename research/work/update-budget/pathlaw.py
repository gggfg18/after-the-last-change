"""Independent finite-path check for the common-event bound B1–B4."""
from fractions import Fraction as Fr
from itertools import product
from math import log,exp,log2,ceil
import numpy as np
from scipy.special import xlogy
m=7
p=Fr(19,20);z=Fr(251,100)
assert (2*z-1)*z**6<1024<4*Fr(5,2)**7
lo=Fr(992699168020,10**12);hi=lo+Fr(1,10**12)
assert lo**m<p<hi**m
h=-xlogy(float(p),float(p))-xlogy(float(1-p),float(1-p))
assert 2**49<859*10**12<p/(1-lo)**7<p/(1-hi)**7<860*10**12<2**50
print("B1 and B4",float((2*z-1)*z**6),-m*float(p)*log(1-float(p)**(1/m))-h,float(p)/(1-float(p)**(1/m))**m)
rng=np.random.default_rng(70245)
# s_j = 1,2,4,8 ; u_j=3,6,12. Check joint success with distinct old/new events.
# A two-state example uses overlapping allowed labels rather than actual age:
# the necessary conditions on each segment are X[s_j]=0 and X[u_j]=1.
paths=np.array(list(product(range(2),repeat=13)),int)
success=np.all(paths[:,[1,2,4]]==0,axis=1)&np.all(paths[:,[3,6,12]]==1,axis=1)
assert np.any(success)
def kl(x,y):
    sel=x>0
    return x[sel]@np.log(x[sel]/y[sel])
for j in range(30):
    X,Y=rng.uniform(.05,.95,size=2)
    K=np.array([[1-X,X],[Y,1-Y]])
    pi=np.array([Y,X])/(X+Y)
    w=rng.dirichlet([3.,2.])
    v=w@np.linalg.matrix_power(K,12)
    a,b=paths[:,:-1],paths[:,1:]
    P=w[paths[:,0]]*K[a,b].prod(axis=1)
    R=v[paths[:,-1]]*K[b,a].prod(axis=1)
    G=pi[paths[:,-1]]*K[b,a].prod(axis=1)
    assert abs(P.sum()-1)+abs(G.sum()-1)+abs(R.sum()-1)<1e-12
    prob=P[success].sum()
    S=P*success/prob
    F=(P*(~success))/(1-prob)
    q=np.array([np.linalg.matrix_power(K,j)[paths[:,2*j],0] for j in [1,2,4]])
    C=(-np.log1p(-q))@S; D=(-np.log(q))@S
    assert C.sum()<=-log(prob)+1e-10
    assert kl(S,R)>=D.sum()-1e-10
    assert D.sum()>=-3*log(1-prob**(1/3))-1e-10
    ent=-prob*log(prob)-(1-prob)*log(1-prob)
    assert abs(kl(P,R)+ent-prob*kl(S,R)-(1-prob)*kl(F,R))<1e-10
    assert abs(kl(P,R)-kl(w,pi)+kl(v,pi))<1e-10
    assert kl(S,G)<=log(max(w/pi))-log(prob)+1e-10
for a in [1.01,1.1,1.5,2.,5.]:
    c=(1+a*a)/2.
    for R in [25.1,1024,1e5,1e25]:
        k=ceil(log(R/a**2)/log(c))
        assert a*a*c**(k-1)<R<=a*a*c**k
print("Conditional path laws tested in 30 examples with 8192 paths each.")
