"""Reconstruct the sums in M2–M4 without fitting a time series."""
from math import pi,log,floor,log2,ceil,sqrt
from itertools import product
import numpy as np
from numpy.linalg import norm
rng=np.random.default_rng(30821)
def U(d):
    A=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    return np.linalg.qr(A)[0]
for d in [3,6,11]:
    for trial in range(8):
        p=np.diag([1.]+[0.]*(d-1))
        q=np.eye(d)-p
        z=p-q
        u=U(d)
        if trial%2:
            v=np.eye(d,dtype=complex);v[1:,1:]=U(d-1)
            u=v@np.roll(np.eye(d),1,axis=0)
        b=p@u@p+q@u@q;c=u-b
        y=p[:,0];x=u@y
        delta=norm(c@y)**2
        bn=np.eye(d);S=np.zeros_like(u)
        for k in range(7):
            s=norm(bn@x)**2
            assert abs(s-norm(np.linalg.matrix_power(p@u@p,k)@p@x)**2-norm(np.linalg.matrix_power(q@u@q,k)@q@x)**2)<1e-12
            S+=bn@c@c.conj().T@bn.conj().T
            avg=np.zeros_like(x)
            for choices in product([u,z@u@z],repeat=k):
                out=x
                for op in choices:out=op@out
                avg+=out/2**k
            assert norm(avg-bn@x)<1e-11
            assert norm(bn@c@y)+1e-12>=sqrt(s)-sqrt(max(0,1-delta))
            bn=bn@b
            assert norm(S+bn@bn.conj().T-np.eye(d))<1e-11
for N in (2,3,10,100):
    u=np.roll(np.eye(N+1),1,axis=0);u[0,:]=0;u[:,0]=0
    v=np.eye(N+1)[:,1]
    assert sum(norm(np.linalg.matrix_power(u,k)@v)**2 for k in range(N+1))==N
assert 1+ceil(1+99*.99)==101
print("M1–M8: telescoping, branch products, bit interference and discrete cycles OK")
for R in (1,1.99,3,7.95,15.99,33,100):
    for a in (0,.5,1.0,1.2):
        J=floor(log2(R));L=2**J
        t=np.linspace(1,R,1001)
        w=lambda s:s**a
        x=((2*R)**(a-1)-1)/(a-1) if a!=1 else log(2*R)
        x+=(2*R)**(a-1)
        width=0;prev=0;density=np.array([1.]);f=np.ones_like(t)
        for j in range(J+1):
            ell=2**j
            M=4*L//ell
            n=ceil((w(2*ell)+log(x))/log(3))+j+6
            m=n-prev;prev=n
            width+=m*pi/ell
            for _ in range(m):density=np.convolve(density,np.ones(M)/M)
            v=pi*t/ell
            y=np.sin(v)/(M*np.sin(v/M))
            assert np.max(abs(y[t>=ell]))<1/3
            f*=y**m
        assert width<32*x and 2*density.size<=2+82*R*x
        h=pi/(2*L);energy=h*np.arange(density.size)
        assert abs(density.sum()-1)<1e-11 and density@energy<width
        def overlap(s):return density@np.exp(-1j*s*energy)
        assert abs(overlap(1))<1e-12 and abs(overlap(4*L)-1)<2e-11
        assert max(abs(abs(overlap(s))-abs(u)) for s,u in zip(t[::24],f[::24]))<1e-10
assert (2*sqrt(2)+3*(3+2/sqrt(3))*32)/729<1
print("M9 finite spectra and error budgets OK")
