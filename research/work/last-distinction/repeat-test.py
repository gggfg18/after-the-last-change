"""Finite checks of the two-time projection and small future signal (G)."""
from math import atan, isclose, log, pi, sqrt

import numpy as np
from scipy.special import roots_legendre, logsumexp

nodes, weights = roots_legendre(192)
nodes, weights = (nodes + 1) / 2, weights / 2


def log_bound(delta, energy, s):
    y = delta**2/(16*energy)
    # atan subtraction is ill conditioned when s/y is large.
    omega = atan(s*y/(y*y + 2*s*s))/pi
    actual = (atan(2*s/y)-atan(s/y))/pi
    assert abs(omega-actual) < 3e-16
    assert 0 < omega <= atan(s/y)/pi
    # Bound the ordinary mean using the largest Poisson kernel on [0,s].
    return y, log(pi*omega*y/s) + 2/omega*log(delta/4)


def norm2(v):
    return np.vdot(v,v).real


def trial(h, psi, P, s, quadrature=True):
    """h is the diagonal of H in its eigenbasis, P is in that same basis."""
    assert np.all(h>=0) and np.allclose(P@P,P) and np.allclose(P,P.conj().T)
    assert isclose(norm2(psi),1,abs_tol=1e-13)
    assert np.linalg.norm(P*h-h[:,None]*P)>1e-6
    E = np.dot(h,abs(psi)**2)
    flip = P@psi
    phase = lambda z: np.exp(-1j*h*z)
    delta = abs(np.linalg.norm(P@(phase(-s)*psi))-np.linalg.norm(flip))
    assert E>0 and delta>1e-10
    y,lower = log_bound(delta,E,s)
    def comm(z):
        u=phase(z)
        return P@(u*psi)-u*flip
    amps = [np.linalg.norm(comm(z)) for z in (-1j*y,-s-1j*y)]
    assert max(amps)+1e-13>=delta/4
    assert norm2((phase(-1j*y)-1)*psi)<=E*y+1e-13
    I=np.eye(len(h))
    for t in (0.,s/27,s/4,s,1.7*s,6.5*s):
        u=phase(t)
        # Unnormalised Lüders branches, without conditioning on either outcome.
        prob = norm2(P@(u*(psi-flip)))+norm2((I-P)@(u*flip))
        assert abs(prob-norm2(comm(t)))<2e-12
        assert 0<=prob<=1+1e-12
    # Integrate the exponential sum exactly before evaluating the logarithm.
    C=P*psi[None,:]-np.diag(flip)
    z=(h[:,None]-h[None,:])*s/2
    K=np.exp(-1j*z)*np.sinc(z/pi)
    avg=np.trace(C@K@C.conj().T).real
    assert 0<avg<=1+1e-12 and log(avg)>=lower-1e-10
    if quadrature:
        numerical=np.dot(weights,[norm2(comm(t*s)) for t in nodes])
        assert abs(numerical-avg)<2e-12
    return E,np.dot(h,abs(flip)**2+abs(psi-flip)**2)


def finite():
    rng=np.random.default_rng(20261216)
    count=0
    for d in (2,3,5,8,13):
        for k in range(12):
            h=np.sort(rng.uniform(0,6,d))
            if k%2==0:h[0]=0
            psi=rng.normal(size=d)+1j*rng.normal(size=d)
            psi/=np.linalg.norm(psi)
            A=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
            Q=np.linalg.qr(A)[0][:,:1+k%(d-1)]
            trial(h,psi,Q@Q.conj().T,rng.uniform(.04,4))
            count+=1
    # The initial energy is fixed while the measured mean energy diverges.
    psi=np.array([1.,1.,0.])/sqrt(2)
    v=np.array([1.,1.,2.])/sqrt(6)
    for top in (10,10**4,10**8):
        E,post=trial(np.array([0.,1.,float(top)]),psi,np.outer(v,v),pi,False)
        assert isclose(E,.5) and post>top/3
    print('G: %d noncommuting trials, 3 high post-measurement energy tests passed.'%count)


def uniform_sum():
    # h=(2*pi/s)*sum_j X_j with X_j uniform on [0,1].
    # Compute one-factor Fourier integrals independently, then take log moduli.
    ns=(1,2,3,5,8,16,32,64,256,1024,4096)
    for s in (.125,1.,7.):
        h=2*pi*nodes/s
        assert abs(np.dot(weights,np.exp(1j*s*h)))<1e-13
        assert isclose(np.dot(weights,h),pi/s,rel_tol=1e-13)
        for r in (.01,.125,.5,.875,1.25,2.1,5.75,10.125):
            freq=1+r
            z=np.dot(weights,np.exp(-1j*(s+s*r)*h))
            target=np.exp(-1j*pi*freq)*np.sinc(freq)
            assert abs(z-target)<2e-13
            for n in ns:
                logd=2*n*log(abs(z))
                assert abs(logd-2*n*log(abs(target)))<2e-7
                assert logd<=-2*n*log(pi)
        for n in ns:
            _,lower=log_bound(1.,n*pi/s,s)
            # On 1/3 <= t/s <= 2/3, the numerator is >= sqrt(3)/2.
            middle=-log(3)+2*n*log(3*sqrt(3)/(10*pi))
            logavg=logsumexp(np.log(weights)+2*n*np.log(abs(np.sinc(1+nodes))))
            assert lower<middle<=logavg<=-2*n*log(pi)
    print('G: uniform-sum spectrum, 3 time scales, n=1 to 4096, log bounds passed.')


if __name__=='__main__':
    finite()
    uniform_sum()


def scalar_grid():
    """G13–14. Test fixed sample points, not an exhaustive exponential grid."""
    rng=np.random.default_rng(753191)
    count=0
    for dim in (2,3,6):
        for _ in range(24):
            h=np.sort(rng.uniform(0,5,dim))
            h[0]=0
            psi=rng.normal(size=dim)+1j*rng.normal(size=dim)
            psi/=np.linalg.norm(psi)
            Q=np.linalg.qr(rng.normal(size=(dim,dim))+1j*rng.normal(size=(dim,dim)))[0]
            P=Q[:,:dim//2]@Q[:,:dim//2].conj().T
            s=rng.uniform(.5,3.)
            U=lambda z:np.exp(-1j*h*z)
            past=U(-s)*psi
            alpha=abs(norm2(P@past)-norm2(P@psi))
            if alpha<.15:
                continue
            count+=1
            E=np.dot(h,abs(psi)**2)
            X=E*s
            A=P-U(-s)[:,None]*P*U(s)[None,:]
            assert np.linalg.norm(A,2)<=1+2e-14
            f=lambda z:np.vdot(past,A@(U(z)*psi))
            amp=lambda t:np.linalg.norm(P@(U(t)*psi)-U(t)*(P@psi))
            assert abs(abs(f(-s))-alpha)<2e-14
            y=alpha**2/(4*E)
            assert abs(f(-s-1j*y))>=alpha/2-2e-14
            omega=atan(s*y/(y*y+2*s*s))/pi
            logL=log(alpha/2)/omega
            # N=2**p, all multiples of s/256 lie on the large grid.
            p=max(8,int((log(4*X)-2*logL)/log(2))+1)
            assert (log(X)-p*log(2))/2<=logL-log(2)
            peak=signal=0.
            for j in range(257):
                t=j*s/256
                a,b=amp(t),amp(t+s)
                assert abs(f(t))<=a+b+2e-14
                peak=max(peak,abs(f(t)))
                signal=max(signal,a*a,b*b)
                for m in (7,65,521):
                    nearest=round(j*m/256)*s/m
                    assert abs(f(t)-f(nearest))<=sqrt(X/m)+2e-14
            assert log(peak)>=logL and log(signal)>=2*logL-log(16)
    assert count>=10


def cancel_grid():
    """G14. Add a nonnegative Fourier density on theta=h*s/N."""
    for n,N in ((3,2),(5,8),(6,12),(8,40),(10,120),(12,400),(14,1400)):
        assert 2*N<=pi**(n/2)
        k=np.arange(N,3*N+1)
        c=(np.exp(-1j*pi*k/N)*np.sinc(k/N))**n
        mass=2*sum(abs(c))
        assert 0<mass<=2*(2*N+1)*pi**(-n)
        M=1<<(8*N).bit_length()
        coeff=np.zeros(M,complex)
        coeff[0]=mass
        coeff[k]=-c
        coeff[-k]=-c.conj()
        # No aliasing at degrees up to 3*N. Triangle inequality also proves
        # nonnegativity between sampled angles, independent of the grid.
        density=np.fft.ifft(coeff)*M
        assert max(abs(density.imag))<=2e-14*mass
        assert min(density.real)>=-2e-14*mass
        assert abs(density.real.mean()-mass)<=2e-14*mass
        for idx in (1,M//5,M//2,M-1):
            angle=2*pi*idx/M
            direct=mass-2*np.real(np.dot(c,np.exp(1j*k*angle)))
            assert abs(direct-density.real[idx])<=1e-11*mass
        correction=np.fft.fft(density.real)/M
        residual=(c+correction[k])/(1+mass)
        assert max(abs(residual))<=2e-14*mass
        # The new P projects on the new past state. Include the tiny
        # numerical overlap at t=0 rather than assuming it vanishes.
        assert max((abs(residual)+abs(residual[0]))**2)<1e-26
        for s in (.125,1.,7.):
            added=N/s*(pi*mass-2*sum(c.imag/k))
            assert 0<=added<=2*pi*N*mass/s
            assert added<=12*pi*N*N*pi**(-n)/s
            energy=(n*pi/s+added)/(1+mass)
            assert 0<energy<=n*pi/s+3*pi/s


if __name__=='__main__':
    scalar_grid()
    cancel_grid()

def circle_test():
    """G16–20. Check the arc construction and its half-frequency identity."""
    from scipy.integrate import quad
    from scipy.special import expit
    for N in (8, 32, 128):
        ell=log(N)
        sigma=ell**.25
        L=ell/(2*pi)+pi*sigma**2
        negative=quad(lambda v: np.exp(-v*v)/sqrt(pi)*expit(-2*pi*(L+sigma*v)),
                      -14,14,epsabs=1.e-16)[0]
        assert 0<negative<1/N
        j=np.arange(N)
        dif=j[:,None]-j[None,:]
        T=np.divide(1.,dif,where=dif!=0,out=np.zeros((N,N)))
        val,V=np.linalg.eigh(pi*np.eye(N)-1j*T)
        assert abs(val[0]-(pi-np.linalg.norm(T,2)))<1e-12
        B=N*val[0]
        assert B>=(2/pi)*log(2*N/B)-1e-9
        assert np.max(abs(np.convolve(V[:,0],V[::-1,0].conj())))>1-1e-11
        for r in (3,4,6):
            K=3*(1<<16)
            theta=2*pi*np.arange(K)/K-pi
            inside=abs(theta)<pi/r-1e-12
            angles=theta[inside]
            z=np.tan(angles/2)
            c=np.tan(pi/(2*r))
            t=.5+z/(2*c)
            u=np.log(t/(1-t))
            wa=(1+z*z)/(4*c*t*(1-t))
            assert np.max(abs((1+np.cosh(u))*(1+(c*np.tanh(u/2))**2)/(2*c*wa)-1))<1e-9
            F=np.zeros(K,dtype=complex)
            F[inside]=(sigma*sigma/pi)**.25*np.sqrt(wa)*np.exp(1j*(L*u-angles/2)-.5*(sigma*u)**2)
            q=(2*pi/K**2)*abs(np.fft.fft(F))**2
            assert abs(np.sum(q)-1)<2e-11
            assert abs(q[K//2:].sum()-negative)<1e-13
            # K divisible by r*N, folding is exact on these finite FFT bins.
            assert K%(r*N)==0
            mu=q.reshape(-1,r*N).sum(axis=0)
            assert np.max(abs(np.fft.fft(mu)[N:(r-1)*N+1]))<2e-11
            X=(2*pi/r)*np.dot(np.arange(r*N),mu)
            assert X>=2*(1-1/(r-1))*log(2*N/X)/pi-1e-10
    cap=20*pi+4*pi*10000*pi**(-20)*(1+10000/19)
    assert 62.83<cap<63
    print('G13-20 grid cancellation, resource bounds, 9 arc tests and 3 matrix sizes OK.')

if __name__=='__main__':
    circle_test()
