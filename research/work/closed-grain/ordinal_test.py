"""CF63-72. Finite identities, not a simulation of an infinite past."""
import numpy as np
from numpy.linalg import norm
def close(x,y):assert norm(x-y)<3e-11
def outer(v):return np.outer(v,v.conj())
rng=np.random.default_rng(7563)
d=29
I=np.eye(d,dtype=complex)
def unitary(d):return np.linalg.qr(rng.standard_normal((d,d))+1j*rng.standard_normal((d,d)))[0]
# A weighted shift rotated on the full space. The last 2 states only alternate.
s=np.zeros_like(I)
for n in range(1,d-2):s[n-1,n]=1
s[d-1,d-2]=s[d-2,d-1]=1
w=unitary(d)
S=w@s@w.conj().T
def T(B):return S.conj().T@B@S
A=I-T(I)
close(A,outer(w[:,0]))
Q=I-w[:,-2:]@w[:,-2:].conj().T
P=I-Q
E=unitary(d)
B=E[:,:10]@E[:,:10].conj().T
# Positive powers T^j(A) give the effect for exactly j further events.
R,J,M=A,np.zeros_like(I),I.copy()
table=[]
for j in range(d+2):
    table.append(J)
    close(J,I-M)
    close(R,outer(w[:,j]) if j<d-2 else 0.)
    R,J,M=T(R),J+R,T(M)
close(J,Q)
for p in (0.,.13,.37,.5,1.):
    def X(n):
        return p*outer(w[:,n])+(1-p)*outer(w[:,d-2+n%2])
    for n in range(d-2):
        rho=X(n)
        if n:un=X(n-1)
        else:un=(1-p)*outer(w[:,-1])
        close(S@rho@S.conj().T,un)
        close(np.trace(rho@T(B)),np.trace(un@B))
        close(np.trace(rho@A),p*(n==0))
        close(np.trace(rho@(I-P)),p)
        close(np.trace(rho@Q),p)
        for j,Qj in enumerate(table):
            close(np.trace(rho@Qj),p*(n<j))
            close(np.trace(rho@(Q-Qj)),p*(n>=j))
    # Expected count in H_m on the whole example when m fits in the truncation.
    for m in range(1,d-2):
        expected=m*int(p>=1/m)
        assert expected<=m*m
        for eps in (.01,.15,.4,.8):
            x=p*int(p<eps and expected>0)
            assert x<=eps*(x+1-p)+1e-12
for m in range(d-2):
    for n,Qn in enumerate(table):
        val=max((w[:,j].conj()@(Q-Qn)@w[:,j]).real for j in range(m+1))
        close(val,float(n<=m))
print('CF65-72: rotated countdown, alternating dark states, exact stop windows, compact tail and projected escape bounds attained')
# A continuation with multiple outcomes, initial density not diagonal with the effect.
d=8
iso=unitary(3*d)[:,:d]
L=[iso[:d,:],iso[d:2*d,:]]
A=iso[2*d:,:].conj().T@iso[2*d:,:]
T=lambda b:sum(k.conj().T@b@k for k in L)
rho=outer(unitary(d)[:,0])
assert norm(rho@A-A@rho)>1e-3
R=A
M=np.eye(d)
W=np.zeros_like(M,dtype=complex)
branches=[rho]
for j in range(11):
    close(np.trace(rho@R),sum(np.trace(b@A) for b in branches))
    W+=R;M=T(M)
    close(W,np.eye(d)-M)
    branches=[k@b@k.conj().T for k in L for b in branches]
    close(1-np.trace(rho@W),sum(np.trace(b) for b in branches))
    R=T(R)
print('CF65: exact 0 through 10 successor counts verified against a binary tree with noncommuting effects')
# The finite-dimensional uniform support argument uses positivity, not a uniform decay rate.
for survival in (.01,.3,.99,.999):
    a=1-survival
    for n in (1,3,15,40):
        assert 1-survival**n<=n*a+1e-12
# A compact nonlinear state set has no affine termination effect.
x=np.array([.25,.5,1.])
M=np.column_stack((1-x,x))
y=np.array([0.,0.,1.])
assert np.linalg.matrix_rank(np.column_stack((M,y)))==3
print('CF72 nonlinear check: three points rule out any common linear termination effect')
