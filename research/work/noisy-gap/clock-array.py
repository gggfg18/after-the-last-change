"""Independent finite tests for clock-array.md. Run with -B -W error."""
import math
from itertools import product
import numpy as np
from scipy.special import ndtr, gammaln, xlogy
from scipy.optimize import brentq

rng=np.random.default_rng(139928)
def binlaw(n,x):
    k=np.arange(n+1)
    p=(1+x)/2
    v=gammaln(n+1.)-gammaln(k+1.)-gammaln(n-k+1.)
    y=np.exp(v+xlogy(k,p)+xlogy(n-k,1-p))
    return y/y.sum()
def tv(p,q):return .5*np.abs(p-q).sum()
def entropy(p):return -xlogy(p,p).sum()
def js(p,q):return entropy((p+q)*.5)-.5*(entropy(p)+entropy(q))
def chord():
    for n in (1,2,4,6):
        x=np.array(list(product([0,1],repeat=n)))
        k=x.sum(axis=1)
        d=np.abs(x[:,None]-x[None,:]).sum(axis=2)
        def mat(z):
            return abs(z)**d*np.exp(1j*np.angle(z)*(k[:,None]-k))
        for _ in range(7):
            y=rng.uniform(-.55,.55)
            p,q=rng.uniform(-.42,.42,2)
            b=math.sqrt(1-y*y)
            lo=tv(binlaw(n,p),binlaw(n,q))
            hi=tv(binlaw(n,p/b),binlaw(n,q/b))
            assert lo<=hi+1.e-12
            diff=mat(p+1j*y)-mat(q+1j*y)
            # Schmidt amplitudes including arbitrary input memory.
            for w in [np.full(2**n,2**(-n)),rng.dirichlet(np.ones(2**n))]:
                val=.5*np.abs(np.linalg.eigvalsh(diff*np.sqrt(np.outer(w,w)))).sum()
                assert val<=hi+1.e-12
                if np.ptp(w)<1.e-12: assert lo<=val+1.e-12
    for scale in (.05,.5,1.2,3.):
        a,b=1.4/256,(1.4-scale)/256
        assert abs((1+tv(binlaw(65536,a),binlaw(65536,b)))/2-ndtr(scale/2))<1e-5
    print('B2 channel bounds: 56 quantum comparisons and 4 transition scales.')
def shared():
    x=np.arange(4096)*2*np.pi/4096
    n=24
    a=np.sqrt(2/(n+2))*np.sin((np.arange(n+1)+1)*np.pi/(n+2))
    s=np.dot(a[1:],a[:-1])
    assert abs(s-math.cos(np.pi/(n+2)))<1e-14
    def density(u):
        return 1+sum(2*np.exp(-u*j*j)*np.cos(j*(x-.8*u)) for j in range(1,9))
    ker=np.abs(np.fft.fft(a,len(x)))**2
    measure=lambda y:np.fft.ifft(np.fft.fft(ker)*np.fft.fft(y)).real/len(x)
    for u in (4.,6.,8.):
        p,q=density(u),density(u+.51)
        d=abs(np.exp((-1+.8j)*u)-np.exp((-1+.8j)*(u+.51)))
        assert abs(tv(p,q)/len(x)/d-2/np.pi)<1e-5
        assert abs(tv(measure(p),measure(q))/len(x)/d-s*2/np.pi)<1e-5
    print('B3 common-phase Fourier and phase POVM checks passed.')
def spiral():
    xs=np.linspace(0,4*np.pi,8201)
    for b in np.geomspace(.0001,12,50):
        f=lambda t:b*np.cos(t)+np.sin(t)-b*np.exp(-b*t)
        theta=brentq(f,np.pi/2,np.pi,xtol=1.e-14)
        u=np.exp((-b+1j)*theta)
        assert max(abs(np.exp((-b+1j)*xs)-(1+u)/2))<=abs(1-u)/2+1.e-12
    for n in (1,8,64,512):
        a=.018
        p=binlaw(n,a/np.sqrt(n))
        q=binlaw(n,-.36*a/np.sqrt(n))
        assert abs(js(p,q)/((a*1.36)**2/8)-1)<.0003
    print('B6 enclosing disks and weak-signal coefficients verified.')
def mixed():
    for n in (2,3,6,8):
        x=np.array([v for v in product([0,1],repeat=n) if sum(v)==n//2])
        d=np.abs(x[:,None]-x[None,:]).sum(axis=2)
        k=len(x)
        swap=(d==2).astype(float)
        assert np.all(swap.sum(axis=1)==n*n//4)
        r=.02/np.sqrt(n)
        m=r**d
        assert np.linalg.norm(m@swap-swap@m)<1e-12
        p=np.linalg.eigvalsh(m)/k
        q=np.ones(k)/k
        assert abs(js(p,q)/((n*n//4)*r**4/8)-1)<.002
        angles=np.arange(200)*np.pi/100
        for c in (0.,.05,.45,1.):
            y=angles[:,None]-angles[None,:]
            if c==1:weights=np.eye(1,len(angles)).ravel()
            else:weights=(1+sum(2*c**(j*j)*np.cos(j*angles) for j in range(1,20)))/len(angles)
            chi2=weights@np.expm1(n*np.log1p(2*r*r*np.cos(y)))@weights
            assert chi2<=2*n*r*r*c*c+4*n*(n-1)*r**4+1e-13
    print('B5, B7 mixed phase data and swap sector coefficients passed.')
def spins():
    X=np.array([[0,1],[1,0]],complex)
    Y=np.array([[0,-1j],[1j,0]])
    Z=np.diag([1,-1])
    for n in range(2,9):
        def total(M):
            return sum(np.kron(np.kron(np.eye(2**k),M),np.eye(2**(n-1-k))) for k in range(n))
        x,y,z=map(total,[X,Y,Z])
        D=(x@x+y@y-2*n*np.eye(2**n))/4
        assert abs(np.trace(D@D).real/2**n-n*(n-1)/4)<1e-12
        e=np.linalg.eigvalsh(x@x+y@y+z@z)
        j=(np.sqrt(e+1)-1)/2
        assert abs(e.mean()-3*n)<1.e-12
        assert np.mean(j**3)<=5*n**1.5
    print('B8 total spin moments and mean exchange operator passed.')
def large():
    # B9 channel simulation and explicit strong-signal scale.
    for a in (16.,100.,1.e4,1.e7):
        R=.01
        n=(a/R)**2
        alpha=a**(-.5)
        p=.7
        ell=math.sqrt(1+p*p)
        r0=R*a**(-.25)
        r=np.linspace(r0,r0+a**.1/(ell*math.sqrt(n)),31)
        mid=r[len(r)//2]
        z=r*np.exp(-1j*p*np.log(r/mid))*(1+1j*p)/ell
        m=z.imag[len(z)//2]
        q=z.real/((1-alpha)*np.sqrt(1-m*m))
        w=m+(z.imag-m)/alpha
        assert max(abs(q))<1 and max(abs(w))<1
        np.testing.assert_allclose((1-alpha)*(np.sqrt(1-m*m)*q+1j*m)+1j*alpha*w,z,atol=1e-14)
        assert n/alpha*max(abs(z.imag-m))**2<a**(-.6)
    print('B9 tangent simulation and side-information scaling passed.')
def energy():
    for n in (2,4,6):
        x=np.array(list(product([0,1],repeat=n)))
        k=x.sum(axis=1)
        d=np.abs(x[:,None]-x[None,:]).sum(axis=2)
        for _ in range(6):
            R=rng.uniform(.003,.2)
            c=rng.uniform(.005,.9)
            m=R**d*c**((k[:,None]-k[None,:])**2)
            p=rng.dirichlet(np.ones(2**n))
            p[1:]*=.01
            p[0]=1-p[1:].sum()
            q=2*np.outer(p,p)/(p[:,None]+p[None,:])
            S=(q*(m-np.eye(len(m)))**2).sum()
            assert S<=4*(p@k)*R**2*(c**2+(1+R**2)**(n-1)-1)+1e-13
            w=m[k==1][:,k==1].mean()
            assert abs(w-1/n-(1-1/n)*R**2)<1.e-12
            z,v=R*np.exp(1j*rng.normal(size=2))
            overlap=z.conjugate()*v
            phase=math.asin(-overlap.imag/(1-R**2))
            b=overlap+(1-R**2)*np.exp(1j*phase)
            assert abs(b.imag)<1e-12 and b.real>=np.exp(-abs(z-v)**2)
            assert p@(b.real**k)>=b.real**(p@k)-1.e-12
    print('B10-B11 energy-weighted inequalities, isometries and single-excitation packets passed.')
def fixed():
    for n in range(2,10):
        for k in range(1,n):
            x=np.array([s for s in product([0,1],repeat=n) if sum(s)==k])
            d=np.abs(x[:,None,:]-x[None,:,:]).sum(axis=2)
            D=(d==2).astype(float)
            q=k*(n-k)
            for r in (0.,.02,.45,.96):
                M=r**d/len(x)
                mean=np.trace(M@D)
                variance=np.trace(M@D@D)-mean**2
                assert abs(mean-q*r*r)<1.e-11
                assert abs(variance-q*(1+(n-2)*r*r-(n-1)*r**4))<1.e-10
    print('B12 swap moments in 144 fixed excitation examples passed.')
if __name__=='__main__':
    fixed()
    energy()
    chord()
    shared()
    spiral()
    mixed()
    spins()
    large()
