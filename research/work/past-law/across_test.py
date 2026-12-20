"""Finite checks of point symmetry, pulse gaps, the three joins and the J proof.
No finite check decides the statements about all derivatives or comeagre sets.
"""
import math
import numpy as np
from fractions import Fraction as F

def point():
    # Degenerate coframe with arbitrary complementary plane.  L reverses
    # internal time.  Keep the internal rotation and boost blocks separate.
    rng=np.random.default_rng(471)
    L=np.diag([-1.,1,1,1])
    e=np.diag([0.,1,1,1])
    for _ in range(64):
        J=np.eye(4)
        J[0,0]=-1
        J[0,1:]=2*rng.normal(size=3)
        assert np.allclose(J@J,np.eye(4)) and np.allclose(L@e@J,e)
        K=np.zeros_like(e)
        K[1:,1:]=rng.normal(size=(3,3))
        K+=K.T.copy()
        assert np.allclose(K+L@K@J,2*K)
        # F^ij transforms as a two-form on spacetime for each spatial pair.
        B=rng.normal(size=(4,4))
        B=B-B.T
        assert np.allclose((B-J.T@B@J)[0,1:],2*B[0,1:])
        B[0,:]=B[:,0]=0
        assert np.allclose(B,J.T@B@J)
    print('F: 64 complements, spatial Dpi and mixed curvature')

def pulse():
    for j in [10,100,1000,10000]:
        d=np.arange(1,j+1,dtype=float)**-2
        assert d.sum()<math.pi**2/6
        assert math.log(j+1)<np.sqrt(d).sum()<1+math.log(j)
        # H4: the change of slicing does not enlarge spatial gradients.
        for v in [0,1,10]:
            for c in [0,.1,1]:
                if v+c:
                    for a in [.5,1.,1.5]:
                        assert 0<=c/(a*v+c)<=1
    print('H: pulse sums and retiming at 4 finite scales')

def join():
    for j in range(3,15):
        t=F(1,2**j)
        for z2 in [0,t,1]:
            h0=t**2*(z2-t)**2
            assert h0>=0
            if z2==t: assert h0-t**5==-t**5
            assert t**2*(z2*z2+t*t)>=t**4
        # I5 compute log ratio to avoid exponential underflow
        for ratio in [.9,1.,1.1]:
            logr=-2*math.log(ratio)+(-1+.5/(ratio*ratio))/float(t*t)
            assert logr<-.35/float(t*t)
        assert (t**(2*j)+t**j)/t**(j//2)<=2*t**(j-j//2)
    print('I: moving minima and uniform comparison, 12 scales')

def steps():
    # J6: independently compare dz H / dx H to its reduced form.
    for z in [0.,1.,2.,10.,100.,10000.]:
        for x in np.linspace(.102,.198,64):
            y=x/.1-1
            a=math.exp(-1/y)
            b=math.exp(-1/(1-y))
            rho=a/(a+b)
            rp=10*a*b/(a+b)**2*(1/y**2+1/(1-y)**2)
            hx=(1-rho)/(1+z*x)**2+rho+rp*(x-x/(1+z*x))
            hz=-(1-rho)*(x/(1+z*x))**2
            D=1+(2*z*x+z*z*x*x)*rho+z*x*x*(1+z*x)*rp
            assert hx>0 and math.isclose(hz/hx,-(1-rho)*x*x/D,rel_tol=1e-10)
    for L in [1.,4.,15.]:
        for d in [.1,.25,1.]:
            z=0.
            B=max(4.,(4*L/(3*d))**2)
            for _ in range(25000):
                h=d/math.sqrt(1+z)
                T=4/(B+z)
                U=4/(B+z+h)
                assert L*T/6<=h/2 and U+.5*h*U*U>=T
                z+=h
    for n in range(1,100):
        assert n**4+4*n**6+3*n**8<=8*n**8
    print('J: 384 transition samples, 225000 inverse comparison steps, 99 composition bounds')

if __name__=='__main__':
    point()
    pulse()
    join()
    steps()
