"""Deterministic checks for H2 and H4; the topology argument is analytic."""
from math import pi,sqrt,sin,cos
from scipy.integrate import quad
import numpy as np

def integral(f,b):
    return quad(f,0,b,epsabs=1e-12,epsrel=1e-11)[0]

checks=0
for L in [pi/6, pi/2, pi, 9.]:
    for k in [1.,2.,5.5,8.1]:
        for phase in [0,.44,1.2]:
            for eps in [0,.04,.25]:
                a=pi/L
                u=lambda t:1+eps*cos(k*t+phase)
                du=lambda t:-eps*k*sin(k*t+phase)
                ddu=lambda t:-eps*k*k*cos(k*t+phase)
                left=integral(lambda t:(du(t)*sin(a*t)+a*u(t)*cos(a*t))**2+
                                u(t)*ddu(t)*sin(a*t)**2,L)
                right=integral(lambda t:(u(t)*a*cos(a*t))**2,L)
                assert abs(left-right)<1e-10
                if L==pi and eps==0: assert abs(2*left-pi)<1e-11
                checks+=1
print('H2 weighted index form', checks,'including equality on round S3')
eta=np.diag([-1.,1.,1.,1.])
for R in [.4,.8,1.,2.,4.]:
    Ric=np.diag([0.,0.,1/R**2,1/R**2])
    Lambda=.5/R**2
    F=np.zeros((4,4))
    F[2,3],F[3,2]=1/R,-1/R
    T=F@eta@F.T-eta*np.sum((eta@F@eta)*F)/4
    residual=Ric-eta*np.trace(eta@Ric)/2+Lambda*eta-T
    assert np.max(np.abs(residual))<2e-14
    for t in np.linspace(0,2*pi,121):
        k=np.array([1.,cos(t),sin(t),0.])
        assert abs(k@eta@k)<1e-12
        assert abs(k@T@k-sin(t)**2/R**2)<2e-14
print('H4 magnetic product exact stress and null contractions',5*121)
