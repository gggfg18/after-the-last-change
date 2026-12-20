"""Finite checks for D1–D12. No optimization solver and no network required."""
from math import pi, cos, sin, exp, log, tan, sqrt, floor
import numpy as np


def H(z, beta):
    c = np.exp(1j*beta)
    return 1-beta/pi + (np.log(1-z*c)-np.log(1-z/c))/(1j*pi)


def phase_test(N,M):
    p=N+M
    R=p/N
    beta=2*pi/R
    c=2/R/tan(beta/2)
    assert 0<c<2/pi
    # Harmonic function on the central axis. The fifth-order remainder
    # is checked at a small, nonzero point, avoiding angular jumps.
    b_star=1/pi/tan(beta/2)
    d=b_star*beta**3/(6*(1-cos(beta)))
    y=.002
    for t in [0,y,1.5*y]:
        h=H(np.exp(-beta*(y+1j*t)),beta).real
        assert abs(h-c*y-d*(3*t*t*y-y**3))<1e-10
    l=floor(pi/beta)
    roots=np.array([0,l,l+1])
    coeff=np.array([sin(beta),-sin((l+1)*beta),sin(l*beta)])
    assert coeff.min()>=-1e-14
    assert abs(coeff@np.exp(1j*roots*beta))<1e-13

    beta0=.75*beta
    A=2*sin(beta0)/pi
    C=cos(beta0)
    a,b,L=.81,.97,21.
    # All positive geometric convolutions by direct partial sums up to J;
    # for later indices use the geometric remainder from D5.
    v=np.zeros(601)
    v[0]=exp(-L*(1-beta0/pi))
    v[1]=L*A*v[0]
    for j in range(1,len(v)-1):
        v[j+1]=((L*A+2*C*j)*v[j]-(j-1)*v[j-1])/(j+1)
    q=a/b
    ps=np.cumsum(v*q**np.arange(len(v)))
    assert min(ps)>0
    assert q**len(v)/(1-q)<ps[-1]*1e-8
    assert abs(ps[-1]-np.exp(-L*H(q,beta0)))<2e-12

    z=np.exp(-2j*pi*np.arange(p)/p)
    char=(1-b)/(1-b*z)*np.exp(-L*(H(a*z,beta0)-H(a,beta0)))
    rho=np.fft.ifft(char)
    assert np.max(abs(rho.imag))<2e-12
    rho=rho.real
    assert min(rho)>-2e-12 and abs(sum(rho)-1)<1e-12
    target=slice(N,M+1)
    w_hat=np.zeros(p,complex)
    w_hat[target]=char[target]
    w=np.fft.ifft(w_hat)
    assert np.max(abs(w.imag))<1e-13
    w=w.real
    pos=np.maximum(w,0)
    V=np.sum(abs(w_hat-np.roll(w_hat,1)))
    assert np.max(abs(w)*(2*p)*np.sin(pi*np.arange(p)/p))<=V+2e-10
    K=abs(np.fft.fft(np.r_[np.ones(N),np.zeros(M)]))**2/(p*N)
    assert abs(K[0]*R-1)<2e-14
    assert np.max(abs(np.fft.fft(K)[target]))<2e-14
    addition=np.fft.ifft(np.fft.fft(K)*np.fft.fft(pos)).real
    assert min(R*addition-pos)>-2e-14
    mu=(rho-w+R*addition)/(1+R*sum(pos))
    assert min(mu)>-2e-12 and abs(sum(mu)-1)<2e-12
    assert np.max(abs(np.fft.fft(mu)[target]))<2e-12
    X=mu@(2*pi/R*np.arange(p))
    assert X>=c*log(2*N/X)-1e-10
    assert X<=(2*pi/R)*(b/(1-b)+L*A/(2*(1-C)))+2*pi*N*(1+R)*sum(abs(w))+1e-9
    return X


def saddle_bounds():
    k=10000
    factor=2*exp(-2.5)/sqrt(k)
    loss=(5*k/3)/((k/2-1)*(k/2-2))
    assert factor>loss>0
    for d in [.05,.15,1.,5.]:
        for D in [4,16,200]:
            for x in [0.,.5*D,1.*D,2.99*D]:
                lo,hi=0.,(k/(3*d))**(1/3)+1
                for _ in range(70):
                    s=(lo+hi)/2
                    if (x+3*d*s*s)*(s+1/D)<k:
                        lo=s
                    else:
                        hi=s
                r=s+1/D
                assert abs((x+3*d*s*s)*r-k)<1e-9
                assert r<=2*s and 3*d*s*r*r<=2*k and d*r**3<=4*k/3


if __name__=='__main__':
    trials=[(n,m*n+u) for n in (16,37,100,256)
            for m,u in ((2,0),(3,0),(3,1),(4,1),(6,0))]
    values=[phase_test(n,m) for n,m in trials]
    saddle_bounds()
    print("D: 20 harmonic slopes, root factors, coefficient recursions, DFT corrections and 48 saddle tests passed.")
    print("D: example N=100, M=300, trial energy %.6f (upper bound only)."%values[11])
