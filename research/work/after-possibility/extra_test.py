"""Ancillary finite algebra checks; no claim that finite examples prove a limit."""
from math import sin, pi
from fractions import Fraction as Q
from itertools import combinations
import numpy as np


def parts(m, n):
    if n==1:
        yield (m,)
    else:
        for v in range(1, m-n+2):
            for tail in parts(m-v, n-1):
                yield (v,)+tail


def merge_tests():
    # By exchangeability only the fibre sizes matter. Single-particle and Boolean
    # examples use empty and full background respectively; at n=1 the Boolean
    # outcome is always full. The finite-count sharpness is checked at all n.
    d=Q(1,100)
    p=lambda n: 2*d if n==1 else d*n/(n-1)
    worst=Q(0); count=0
    for m in range(1,13):
        for n in range(1,m+1):
            for sizes in parts(m,n):
                TV=(sum(abs(Q(i,m)*p(m)-p(n)/n) for i in sizes)+abs(p(m)-p(n)))/2
                assert TV<=d
                worst=max(worst,TV);count+=1
    assert worst==Q(10,11)*d
    for n in range(2,66):
        vals=[Q((2**k-1)*(2**(n-k)-1),2**n-2) for k in range(1,n)]
        assert min(vals)==Q(1,2)
    print('All',count,'ordered fibre-size lists through 12; max finite TV=1/110, limiting TV=1/100; sharp finite count=1/50.')


def current_test():
    # Finite path version of the boundary quadratic form. Edge resistances sum to one.
    L=31
    r=np.exp(-np.abs(np.arange(L)-L//2)/5)
    r/=r.sum()
    D=np.diff(np.eye(L+1),axis=0)
    norm=0.
    for theta in (.31,1.2,-1.2,2.2):
        z=np.r_[0.,np.cumsum(r)]
        e=np.exp(1j*theta)
        f=1-z+e*z
        b=np.zeros(L+1,dtype=complex); b[0]=-e;b[-1]=1
        a=np.zeros_like(b); a[0]=-1;a[-1]=1
        H=D.T@(D/r[:,None])-np.outer(a.conj(),a)+np.outer(b.conj(),b)
        assert np.linalg.norm(H@f)<1e-10
        ev=np.linalg.eigvalsh(H)
        assert abs(ev[0])<1.e-10 and ev[1]>.05
        assert np.max(abs(2*np.imag(f[:-1].conj()*f[1:])/r-2*sin(theta)))<1.e-12
        assert abs(2*np.imag(np.conj(f[0])*H[0,-1]*f[-1])-2*sin(theta))<1e-12
        # The complete Hermitian matrix, including its endpoint edge, balances every cut.
        flux=2*np.imag(f.conj()[:,None]*H*f[None,:])
        for k in range(1,L+1):
            norm=max(norm,abs(flux[:k,k:].sum()))
    assert norm<1e-10
    print('31-edge weighted paths: flux through each internal edge balanced by the endpoint term.')


def placement():
    from math import sqrt
    for R in (1,2):
        for c in (.1,.99,1.,1.8,2.):
            prev=None
            for n in range(1,24):
                m=[2**i for i in range((n-1)*R+1,n*R+1)]
                ts=[c/R/z for z in m]
                g=lambda r,t:t*t/(sqrt(r*r+t*t)+r)
                Qn=sum(z*t*t for z,t in zip(m,ts))
                E0=sum(z*g(1 if n==1 else 2,t) for z,t in zip(m,ts))
                D=sum(z*(g(1,t)-g(2,t)) for z,t in zip(m,ts))
                if n==1:
                    assert Qn>=3*c*c/16-1e-13
                if prev is not None:
                    assert prev>D
                    if c>=1 and n==2:assert prev-D>1/40
                prev=E0
    print('Both placements R=1,2: 23 levels of the reserve bound, including the critical equality.')


if __name__=='__main__':
    merge_tests()
    current_test()
    placement()
