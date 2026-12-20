"""Finite checks for D1-D13. No claim of numerical optimization of (D7)."""
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal
from scipy.special import airy


def single_exact(d,t,tau,c,size):
    # Centered inverse Fourier sum of C5's incoming/outgoing waves.
    theta=np.arange(size)*2*np.pi/size
    s=tau/d+t/d**3
    pos=(theta>0)&(theta<np.pi)
    st=np.sin(theta[pos])
    ct=np.cos(theta[pos])
    den=(2-d)*ct+1j*d*st
    w=2*d*st**2/(np.pi*abs(den)**2)
    b=den*w/(2j*np.sqrt(d)*st)
    amp=np.zeros(size,dtype=complex)
    amp[pos]=b*np.exp(1j*s*ct)
    amp[-np.where(pos)[0]]=np.conj(b)*np.exp(1j*s*ct)
    q=(2*np.pi)*np.fft.ifft(amp)[:size//3]
    q[0]=np.sum(w*np.exp(1j*s*ct))*2*np.pi/size
    assert abs(np.vdot(q,q)-1)<1e-9
    first=2+int((1-c*d**2)*t/d**3)
    return q, np.sum(abs(q[first:])**2)


def critical_packet():
    d,t,tau,c=1/4,.5,1.,.125
    q,a=single_exact(d,t,tau,c,1<<13)
    j=np.arange(255)
    eig,b=eigh_tridiagonal(np.zeros(256),np.where(j==0,np.sqrt(d)/2,.5))
    exact=b@(np.exp(1j*eig*(tau/d+t/d**3))*b[0,:])
    assert np.linalg.norm(q[:256]-exact)<2e-12
    vals=[single_exact(2.**(-i),t,tau,c,1<<(3*i+4))[1] for i in (3,4,5)]
    # Integral of the Airy convolution with f, using fixed high-order Gauss nodes.
    z,w=np.polynomial.legendre.leggauss(160)
    x=7*(1+z)
    u=15*(1+z)
    factor=(2/t)**(1/3)
    m=factor*airy(factor*(x[:,None]-tau+u-c*t))[0]
    p=7*np.sum(w*(m@(15*w*np.exp(-u/2)))**2)
    assert abs(vals[-1]-p)<.03 and abs(vals[-1]-p)<abs(a-p)
    K=np.sqrt(2*c)
    one=2/np.pi*np.arctan(2*K)
    two=quad(lambda k:abs(np.exp(-1j*k*tau)-np.exp(-tau/2))**2
             /(2*np.pi*(k*k+.25)),-K,K)[0]
    assert two<min(one,1-np.exp(-tau))
    print('D2-3 d=1/8,1/16,1/32 and Airy p(.5):',np.round([*vals,p],6))
    print('D3 tau=1, c=1/8. Early success %.8f, late %.8f, both %.8f'%
          (1-np.exp(-tau),one,two))


def launch(d):
    # Start after the isolated Rabi transfer, use a smooth scalar pulse.
    # b(y)^2 = .4 - .5 integral_0^y sin(pi*r)^4 dr.
    p=np.pi
    a=lambda y: np.where((0<y)&(y<1),np.sqrt(.5)*np.sin(p*y)**2,0.)
    def b(y):
        y=np.clip(y,0,1)
        return np.sqrt(.4-.5*(3*y/8-np.sin(2*p*y)/(4*p)+np.sin(4*p*y)/(32*p)))
    length=round(3/d)
    v=np.zeros(length)
    v[0]=b(0.)
    def rhs(v,y):
        e=np.ones(length-1)*.5/d
        e[0]*=np.sqrt(d)*a(y)/b(y)
        out=np.zeros_like(v)
        out[1:]=e*v[:-1]
        out[:-1]-=e*v[1:]
        return out
    step=d/10
    for j in range(round(1.4/step)):
        y=j*step
        k1=rhs(v,y)
        k2=rhs(v+step*k1/2,y+step/2)
        k3=rhs(v+step*k2/2,y+step/2)
        k4=rhs(v+step*k3,y+step)
        v+=step*(k1+2*k2+2*k3+k4)/6
    target=np.sqrt(d)*a(1.4-np.arange(length)*d)
    target[0]=b(1.4)
    assert abs(np.linalg.norm(v)**2-.4)<1e-7
    return np.linalg.norm(v-target)


def currents():
    rng=np.random.default_rng(3183)
    # D8: include the fictitious left edge and a terminal edge to zero.
    for d in (.1,.05,.025):
        for _ in range(16):
            x=d*np.arange(-1,401)-.4
            q=rng.normal(size=(len(x),3))+1j*rng.normal(size=(len(x),3))
            q[0]=q[-1]=0
            b=np.linalg.norm(q,axis=1)
            h=np.tanh(x)
            j=np.sum((q[1:]*q[:-1].conj()).real,axis=1)
            raw=np.dot(np.diff(h),j)
            free=np.dot((h[2:]-h[:-2])/2,b[1:-1]**2)
            assert abs(free-raw-.5*np.dot(np.diff(h),np.linalg.norm(np.diff(q,axis=0),axis=1)**2))<1e-11
            assert raw<=free-.5*np.dot(np.diff(h),np.diff(b)**2)+1e-12
    # D9: norm derivative on a Gaussian superposition in comoving coordinates.
    c=.125
    err=[]
    for d in (.05,.025,.0125):
        x=np.arange(-4,4,d)
        y=np.exp(-x*x)
        yp=-2*x*y
        ypp=(4*x*x-2)*y
        yppp=(12*x-8*x**3)*y
        flux=c*y*y+(2*y*ypp-yp*yp)/6
        grad=(np.roll(flux,-1)-np.roll(flux,1))/(2*d)
        err.append(np.max(abs((grad-2*y*(c*yp+yppp/6))[1:-1])))
    assert err[-1]<.1*err[0]
    # D11: complex skew-Hermitian realization and the density slack.
    for _ in range(64):
        u=rng.normal(size=4)+1j*rng.normal(size=4)
        u/=np.linalg.norm(u)
        y=rng.normal(size=4)+1j*rng.normal(size=4)
        y-=np.vdot(u,y).real*u
        L=np.outer(y,u.conj())-np.outer(u,y.conj())-np.vdot(u,y)*np.outer(u,u.conj())
        assert np.linalg.norm(L+L.conj().T)<1e-13 and np.linalg.norm(L@u-y)<1e-13
    print('D8-11 flux identities and auxiliary rotations passed.')


if __name__=='__main__':
    critical_packet()
    diffs=[launch(1/N) for N in (16,32,64)]
    assert diffs[-1]<.3*diffs[0] and diffs[-1]<.025
    print('D4 controlled pulse, residual norms:',np.round(diffs,6))
    currents()
