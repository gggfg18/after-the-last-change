"""One trajectory with no clock readings. Algebra plus a deterministic seeded simulation."""
from fractions import Fraction as F
from math import exp,log
import numpy as np
from scipy.stats import poisson
A=[F(2),F(1,2),F(3,2)]
B=[F(1),F(3)]
P=[[a/(a+b) for b in B] for a in A]
O=[[p/(1-p) for p in row] for row in P]
assert P[0][0]==F(2,3) and P[1][0]==F(1,3)
assert O[0][0]/O[1][0]==4
# One spanning tree suffices, 2*3 independent observations are not required.
A1=[row[0] for row in O]
B1=[A1[0]/oj for oj in O[0]]
assert A1==A and B1==B
for a in range(len(A)):
    for b in range(len(B)):
        assert O[0][0]*O[a][b]==O[a][0]*O[0][b]
rng=np.random.default_rng(4139)
n=200000
draw=rng.random(n)
coins=np.array(P,float)
counts=np.zeros((3,2),int);wins=counts.copy()
i=j=0
for z in draw:
    counts[i,j]+=1
    if z<coins[i,j]:
        wins[i,j]+=1;i=(i+1)%3
    else:j=1-j
est=wins/(counts-wins)
assert abs(est[0,0]/est[1,0]-4)<.25
print('J8, 200000 ordered jumps. Ratio estimate',est[0,0]/est[1,0],'true 4. Tree edges',len(A)+len(B)-1)
ta=rng.choice([.2,3.6],size=150000,p=[.7,.3])
K=rng.poisson(ta)
assert abs(K.sum()/ta.sum()-1)<.015
for z in np.linspace(0,1,21):
    assert abs((z**K).mean()-(.7*exp(-.2*(1-z))+.3*exp(-3.6*(1-z))))<.007
print('J9, cumulative estimate/truth',K.sum()/ta.sum())
def success(s,d):
    k=int(s*d/log(1+d))
    return .5*(1+poisson.cdf(k,s)-poisson.cdf(k,(1+d)*s))
for d in (1,.5,.2,.1,.02,.005,.001):
    assert success(1/d**2,d)<.9 and success(80/d**2,d)>.9
    a=1;b=80
    for _ in range(42):
        mid=(a+b)/2
        if success(mid/d**2,d)>.9:b=mid
        else:a=mid
    print('J10 delta=%g, critical mean * delta^2=%.6f'%(d,b))
