"""Offline, finite cross-checks for F5/H1/H4-H7 and I3; not infinite-time evidence."""
from math import exp, log, cos, sin, pi, sqrt
from scipy.integrate import quad
import numpy as np


def test_energy():
    rng=np.random.default_rng(734)
    worst=0.
    for _ in range(300):
        v,G=rng.normal(size=(2,4))
        A=rng.normal(size=(4,4))
        A=(A+A.T)/2
        K=np.linalg.norm(A,2)
        h,M=.45,1.4
        eta=h/(1+K+4.5*M*M)
        H=rng.uniform(h,M)
        vp=-3*H*v-G
        dp=v@vp+v@G+eta*(v@A@v+G@vp)
        assert -dp>=min(2*h,eta/2)*(v@v+G@G)
        p,z,w,a,U=rng.normal(),rng.normal(),rng.normal(),rng.uniform(.9,3),rng.uniform(0,1)
        E=(p*p+w*w+v@v+3*(z/a)**2)/2+U
        pressure=(p*p+w*w+v@v-(z/a)**2)/2-U
        Ep=-3*H*(p*p+w*w+v@v+(z/a)**2)
        worst=max(worst,abs(Ep+3*H*(E+pressure)))
    assert worst<2.e-13
    print('F/H: 300 instantaneous damping estimates; continuity residual %.3g'%worst)


def test_integrals():
    for a in (0.,.25,.75,1.):
        for T in (4.,80.,20000.):
            def J(x):return 1+(log(x) if a==1. else (x**(1-a)-1)/(1-a))
            def b(x):return 1/(x**a*J(x))
            def integ(f):
                return quad(lambda t:exp(t)*f(exp(t)),0,log(T),epsabs=5.e-13,epsrel=5.e-13)[0]
            v=integ(b)
            q=integ(lambda x:x**a*b(x)**2)
            assert abs(v-log(J(T)))<1.e-11 and abs(q-1+1/J(T))<1.e-11
            assert v**2<=(J(T)-1)*q+1.e-12
        print('H: exponent %.2g; phase %.9f weighted integral %.9f at x=20000'%(a,v,q))
    # A finite version of the integration by parts in H4, E(s)=1/(s log(s)^2).
    for a in (0.,1.,1.5,2.):
        X,Y=2.,25.
        integ=quad(lambda x:x**(a-2)*(1+2/x),X,Y)[0]
        rhs=X**(a-2)-Y**(a-2)+quad(lambda x:(1+a/x)*x**(a-2),X,Y)[0]
        assert abs(integ-rhs)<1.e-11


def taper(t):
    if t<=0:return 0.,0.
    if t>=1:return 1.,0.
    f,g=exp(-1/t),exp(-1/(1-t))
    return f/(f+g),f*g*(t**-2+(1-t)**-2)/(f+g)**2


def test_cut():
    for rho in (.018,.012,.008):
        err=0.
        for t in np.linspace(-.25,1.25,301):
            r=rho*(t+1)
            c,dc=taper(float(t))
            for phase in (0.,pi):
                ur=exp(-1/r)*((.25*r*r+c*(1-cos(phase)))/r**2+.5*r
                                +dc/rho*(1-cos(phase))+c*sin(phase)/r)
                assert ur>0
            if r>=2*rho+1.e-10:assert c==1 and dc==0
            err=max(err,2*exp(-1/r)*(1-c))
        print('I: taper radius %.3f, sampled potential deviation %.3g'%(rho,err))


if __name__=='__main__':
    test_energy()
    test_integrals()
    test_cut()
