"""Verify F2 on analytic test spectra and the Gaussian displacement calculation.
The smooth spectral test is for the frequency integrals only. C checks compact profiles.
"""
from math import pi
import numpy as np

def wt(k,p):
    return .5*k/np.tanh(pi*k)*(np.tanh(pi*k)/(pi*k))**p*np.exp(-k**2)

def spec(A,k):
    l=A[1]-A[0]
    return np.exp(-1j*k*(A[1]+A[0])/2)*l*np.sinc(k*l/(2*pi))

def gaussian():
    k=np.geomspace(.005,12,640)
    n=1/np.expm1(2*pi*k)
    a,b=np.sqrt(1+n),np.sqrt(n)
    z0=spec((1,4),k)-3*spec((4,5),k)
    z=1j*z0/(pi*k)
    y=-2*a*b*z/(1+2*n)
    w=np.stack([a*z+b*y,b*z.conj()+a*y.conj()])
    p=np.tanh(pi*k)/(pi*k)*z0
    assert np.max(abs(w-1j*np.stack([a*p,b*p.conj()])))<1e-9
    assert abs(np.sum(abs(w)**2)/np.sum(np.tanh(pi*k)*abs(z)**2)-1)<1e-12
    for ell in (.05,1.,5.,8.):
        Z=np.array([a*z0,b*z0.conj()])
        q=np.exp(1j*k*ell)*z0
        R=np.stack([b*q,a*q.conj()])
        assert abs(np.vdot(Z,R).imag)<1e-9

def check(scale):
    step=pi/scale
    k=(np.arange(3*scale)+.5)*step
    wt1=wt(k,1)
    wt2=wt(k,2)
    # F2 analytic remainder integral, completed with the constant high-frequency tail.
    def bound(w):
        return 4*(step*np.sum(abs(w-1/(2*pi))/k**2)+1/(2*pi*(3*pi)))
    b1,b2=bound(wt1),bound(wt2)
    rows=[]
    for ell in (4,12,24,48,96):
        T=1+ell**2
        for b in (2.,30.,121.):
            t=b+ell
            I=spec((b,t),k)
            J=spec((t,t+T),k)
            whole=spec((0,t),k)
            y=I-ell/T*J
            inner=step*np.sum(wt1*(whole.conj()*y).real)
            var=step*np.sum(wt2*abs(y)**2)
            ub=inner**2/(2*var)
            cost=step*np.sum(wt(k,0)*abs(whole)**2)/2
            assert cost>=ub-1e-9
            assert abs(inner-.5*ell)<b1*(1+ell/T)
            assert abs(var-.5*(ell+ell**2/T))<b2*(1+ell/T)**2
            assert abs(ub-.25*ell)<1.0
            rows.append((inner,var,ub))
    return np.array(rows)
if __name__=='__main__':
    gaussian()
    a=check(16384)
    b=check(32768)
    assert abs(a-b).max()<3e-9
    slope=(b[-1,2]-b[-4,2])/48
    print('15 interval pairs, 2 quadrature resolutions and doubled Gaussian identity OK.')
    print('Slope for a=lambda=1: %.8f, target 0.25'%slope)
    assert abs(slope-.25)<.003
