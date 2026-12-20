"""Illustrations for D, E and H. All assertions are finite checks."""
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
from scipy.linalg import expm
rng=np.random.default_rng(8013)
count=0
for r in range(2,13):
    def E(j):
        P=np.eye(r)
        P[:j+1,:j+1]=1/(j+1)
        return P
    def X(j,t):
        return E(j)+np.exp(-t)*(E(j-1)-E(j))
    P=.79*np.eye(r)+.21*rng.dirichlet(np.ones(r),r)
    B=.74*np.eye(r)+.26*rng.dirichlet(np.ones(r),r)
    H=P@B
    M=lambda x: P@x@B@np.linalg.inv(H)
    for j in range(1,r):
        assert np.linalg.matrix_rank(E(j))==r-j
        for t in (.001,.3,1.4,4.3):
            A=X(j,t)
            assert np.min(A)>-1e-15 and np.allclose(A.sum(axis=1),1)
            assert np.linalg.matrix_rank(A)==r-j+1
            R=np.linalg.eigh(E(j-1))[1][:,j-1:]
            assert abs(np.linalg.slogdet(R.T@A@R)[1]+t)<1e-10
            if j==1:
                assert abs(np.linalg.slogdet(H)[1]-np.linalg.slogdet(P@A@B)[1]-t)<1.e-10
                assert np.allclose(A,expm(t*(E(1)-np.eye(r))))
            for k in range(1,r):
                D=X(k,.7)
                correct=A if k<j else D if k>j else X(j,t+.7)
                assert np.allclose(M(A)@M(D),M(correct))
                count+=1
print("D and E: ranks 2..12, checked products",count)
for m in range(1,17):
    A=np.eye(m+1)-2*np.eye(m+1,k=1)
    target=np.eye(m+1)[0]
    p=linprog(-target,A_ub=np.vstack([A,-A]),b_ub=np.ones(2*m+2),method='highs')
    assert p.success and abs(-p.fun-(2**(m+1)-1))<1.e-7
    assert np.allclose(p.x,2.**np.arange(m+1,0,-1)-1)
    certificate=np.array([2**i for i in range(m+1)])
    assert np.array_equal(certificate@A,target)
    assert sum(certificate)==2**(m+1)-1
print("H3: all 16 primal and dual optima agree")
for n in range(1,50):
    # For every finite piece of the infinite table, take b=1 and an admissible a>0.
    a=F(1,2*n)
    for i in range(1,n+1):
        c=1-i*a
        assert c>0 and i*a+c==1
print("H4: finite prefixes 1..49 admit strict positive assignments")
