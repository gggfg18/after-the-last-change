"""BF43–58: exact block correlations; joint generator vs projection; centering."""
from fractions import Fraction as F
from itertools import product
from math import comb, log, exp
from scipy.linalg import expm
import numpy as np
from numpy.testing import assert_allclose as close
# Couple a branching system (alt. paths through state 1 or 2) to an independent linear death chain.
A=np.array([[0,0,0,0],[1,-1,0,0],[3,0,-3,0],[0,4,1,-5]],float)
n=7
B=np.diag(-np.arange(n))+np.diag(np.arange(1,n),k=-1)
Q=np.kron(A,np.eye(n))+np.kron(np.eye(4),B)
for t in (.05,.7,1.4):
    whole=expm(Q*t)
    close(whole,np.kron(expm(A*t),expm(B*t)),atol=1e-14)
    for i in range(4):
        for j in range(n):
            close(whole[n*i+j].reshape(4,n).sum(axis=1),expm(A*t)[i],atol=1e-14)
            close(whole[n*i+j].reshape(4,n).sum(axis=0),expm(B*t)[j],atol=1e-14)
# Convergence of the linear reference normalization; Euler shift.
for j in (8,100,8192,65536):
    H=sum(1/i for i in range(1,j+1))
    gap=H-log(j)-np.euler_gamma
    assert 0<gap<.5/j
    assert abs(exp(-H)*j-exp(-np.euler_gamma))<.5/j
# Enumerate every finite block schedule, group by initial state, compare all two-branch variances.
for r in range(2,11):
    sums={}
    for a in product((1,2),repeat=r):
        sums.setdefault(a[-1],[]).append(sum(a))
        assert sum(F(x*x,2**i) for i,x in enumerate(a,1))<4
    for c,w in sums.items():
        assert F(sum((y-x)**2 for x in w for y in w),len(w)**2)==F(r-1,2)
    totals={}
    for a in product((1,2),repeat=(r+1)//2):
        v=[x for x0 in a for x in (3-x0,x0)][:r]
        totals.setdefault(v[-1],set()).add(sum(v))
    assert all(len(x)==1 for x in totals.values())
    # Exchanging the current block for any fixed positive number of its remaining steps leaves this observation true.
for n in (4,16,64,256,1024):
    atom=comb(2*n,n)/4**n
    print("independent future blocks=%d gap sd=%.5f P(gap=0)=%.7f, paired gap=0"%(n,(n/2)**.5,atom))
    assert atom<1/(n**.5)
print("BF43–58: product semigroup, projections, harmonic normalization, conditional variance and pairing checked.")
