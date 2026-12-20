"""AF02–07. Check a single-mode comparison solution and constants, NOT long-time dynamics by simulation."""
import numpy as np
from numpy.polynomial.legendre import leggauss
from math import pi, sqrt, exp
def bump(x):
    return np.exp(-1/(1-x*x))
def data(n):
    x,weights=leggauss(n)
    W=weights/4
    y=x/4
    b=bump(x)
    norm=W@(b*np.cos(y))
    w=b/norm
    z=(y[:,None]+.25)*(1+x[None,:])/2-.25
    wy=(y[:,None]+.25)/2*weights[None,:]
    J=np.sum((W*w)[:,None]*wy*(bump(4*z)/norm)*np.sin(y[:,None]-z))
    assert norm>31/512 and w.max()<7 and (W@w)<32/31
    dp=np.sqrt((weights@(2*x*b/(1-x*x)**2)**2)/(weights@(b*b)))
    coupling=sqrt(2*pi/sqrt(3))
    states=[]
    for sign,h in [(1,2*pi/3),(-1,4*pi/3)]:
        start=1+np.arange(3)*h
        assert start[2]+.25<10.25 and (np.diff(start)>.5).all()
        pulse=np.exp(1j*(start[:,None]+y))@(W*w)
        assert np.linalg.norm(pulse-np.exp(1j*start))<1e-12
        assert abs(pulse.sum())<2e-13
        cross=sum((v*z0.conjugate()).imag for j,v in enumerate(pulse) for z0 in pulse[:j])
        phi=.5*coupling**2*(3*J+cross)
        assert abs(phi-1.5*coupling**2*J-sign*pi/2)<1e-12
        states.append(np.array([1,np.exp(1j*phi)])/sqrt(2))
    assert abs(np.vdot(*states))<1e-12
    long=np.outer(states[1],states[1].conj())
    gate=np.kron(np.eye(2)-long,np.eye(2))+np.kron(long,[[0,1],[1,0]])
    for i,s in enumerate(states):
        final=gate@np.kron(s,[1,0])
        assert np.linalg.norm(final-np.kron(s,np.eye(2)[i]))<1e-12
    return np.array([norm,J,dp])
v=data(192)
assert np.max(abs(v-data(128)))<1e-9
assert 900-(3*2*7)**2/2==18 and 40/2-10.75>=40/5
assert .25*exp(-4/3)*31/32>31/512 and (3/8)*512/31<7
print(f'Window cosine integral {v[0]:.10f}, self term {v[1]:.10f}, packet derivative norm {v[2]:.10f}')
print('Verified 2 input spacings, zero ideal final displacement, phase difference pi, controlled write, lower energy and large-time phase derivative constants.')
