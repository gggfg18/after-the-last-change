"""Checks for C1--C12. Finite transforms only, not a test of an infinite future."""
from math import pi, sqrt
import numpy as np
from scipy.fft import dst
from scipy.special import roots_legendre

def angular():
    # Exact reduction of two boundary kernels in C2, averaged numerically.
    z, w = roots_legendre(120)
    angles = 2*pi*np.arange(256)/256
    nx = np.sqrt(1-z[:, None]**2)*np.cos(angles[None,:])
    for r, s, t in ((.3,.7,.1), (1.,1.3,2.), (2.,.6,.82)):
        a = np.cosh(r)-np.sinh(r)*z[:,None]
        b = np.cosh(s)-np.sinh(s)*(np.cos(t)*z[:,None]+np.sin(t)*nx)
        av = .5*(w @ np.mean(1/(a*b),axis=1))
        d = np.arccosh(np.cosh(r)*np.cosh(s)-np.sinh(r)*np.sinh(s)*np.cos(t))
        assert abs(av-d/np.sinh(d))<1e-11

def radial(R, n):
    # v radial profile u=sqrt(4*pi)*sinh(r)*v(r). K^2 v transforms as -u''.
    dr=R/n
    r=np.arange(1,n)*dr
    x=r-2.
    I=abs(x)<1
    u=np.zeros_like(r)
    t=1-x[I]**2
    u[I]=np.exp(-1./t)
    f=np.zeros_like(r)
    f[I]=u[I]*(2/t**2+8*x[I]**2/t**3-4*x[I]**2/t**4)
    u0=u.copy()
    def transform(q):
        return dr*dst(q,type=1)/sqrt(2*pi)
    k=np.arange(1,n)*(pi/R)
    dk=pi/R
    U=transform(u)
    assert np.linalg.norm(transform(f)-k*k*U)<5e-4*np.linalg.norm(transform(f))
    assert abs(dr*(r@f))<1.e-6
    assert abs(dk*(U@U)-dr*(u@u))<1e-12
    # k^2 U uses C3 directly, to avoid f discretization artifacts at frequency zero.
    active=k<180.
    k,U=k[active],U[active]
    a=(sqrt(2/pi)*dr*(r@u0))**2
    def static(g,z):
        # Trapezoid endpoints at k=0 for g(k)^2=z*k^2+O(k^4)
        return .5*dk*(np.sum((g/k)**2)+.5*z)
    uforce=k*k*U
    F=static(uforce,0.)
    factor=sqrt(F/static(U,a))
    hforce=factor*U
    a*=factor*factor
    assert abs(static(hforce,a)-F)<1e-13
    coupling=.055
    def dynamic(g,z,time):
        x=k*time
        y=.5*coupling**2*g**2/(k*k*k)
        w=2*np.sin(x/2)**2
        D=dk*(np.sum(y*w/np.tanh(pi*k))+.5*coupling**2*z*time**2/(4*pi))
        S=dk*(np.sum(y*np.sin(x))+.5*coupling**2*z*time/2)
        W=2*dk*np.sum(k*y*w)
        assert -1.e-13<=W<=4*coupling**2*static(g,z)+1e-10
        return D,S,W
    limit=.5*coupling**2*dk*np.sum(uforce**2/k**3/np.tanh(pi*k))
    slope=coupling**2*a/4
    assert slope>0 and limit>0
    D1,S1,W1=dynamic(uforce,0.,70.)
    assert abs(D1-limit)<1e-10 and abs(S1)<1.e-10
    D2,S2,W2=dynamic(hforce,a,70.)
    D3,S3,W3=dynamic(hforce,a,55.)
    assert abs((D2-D3)/15-slope)<1e-11
    eps=.2
    b1=dynamic(uforce+eps*hforce,eps*eps*a,70.)[0]
    b2=dynamic(uforce+eps*hforce,eps*eps*a,55.)[0]
    assert abs((b1-b2)/15-eps**2*slope)<1.e-11
    # Check all finite chosen instants of a ten-position program.
    l=np.arange(10)
    for time in (0,.1,1,2,3,4,10,100):
        D,S,_=dynamic(uforce,0.,time)
        q=np.exp(-D*(l[:,None]-l[None,:])**2-1j*S*(l[:,None]**2-l[None,:]**2))
        assert np.linalg.eigvalsh(q)[0]>-1.e-11
        assert 1-3*81*limit<=q.real.mean()<=1+1.e-10
    return np.array([F,limit,slope,D1,D2,W1,W2])

def readout():
    # Memory order: data (MSB), first, second, comparator (LSB).
    def cx(c,t):
        i=np.arange(16)
        return np.eye(16)[:,i^(((i>>c)&1)<<t)]
    L=10
    theta=.76
    x=np.array([[0,1],[1,0]])
    rotation=np.kron(np.cos(theta/2)*np.eye(2)-1j*np.sin(theta/2)*x,np.eye(8))
    forward=[cx(3,2),rotation,cx(3,1),cx(2,0),cx(1,0)]
    program=forward+[g.conj().T for g in reversed(forward)]
    seq=[np.eye(16)]
    for g in program:
        seq.append(g@seq[-1])
    assert np.linalg.norm(seq[-1]-np.eye(16))<1e-13
    W=np.zeros((L,16,L,16),complex)
    for i in range(L):
        W[i,:,i,:]=seq[i]
    W=W.reshape(L*16,L*16)
    j=np.arange(L)
    Q=np.exp((2j*pi/L)*np.outer(j,j))/sqrt(L)
    U=W@np.kron((Q*np.exp((-2j*pi/L)*j))@Q.conj().T,np.eye(16))@W.conj().T
    v=np.eye(160)[:,[0,8]]
    for step in range(1,31):
        v=U@v
        w=v.reshape(L,16,2)[step%L]
        assert np.linalg.norm(w-seq[step%L][:,[0,8]])<1e-12
        if step%L==5:
            prob=w[1::2].conj().T@w[1::2]
            assert np.linalg.norm(prob-np.eye(2)*np.sin(theta/2)**2)<1e-12

if __name__=='__main__':
    angular()
    a=radial(192,65536)
    b=radial(256,131072)
    assert max(abs(a-b))<1e-8
    readout()
    print('C: angular identity, two radial resolutions, phase loss, 30 autonomous stages passed.')
    print('C: F=%.8f, balanced D_inf=%.8f, unbalanced slope=%.8f'%tuple(b[:3]))


def shell_checks():
    # Radial half-line representative u=sqrt(4*pi)*sinh(r)*f(r).
    # V=K^{-2}u, P=sin(tK)/K u and G=K^{-2}P.
    from scipy.integrate import cumulative_trapezoid
    dr=1/1024
    r=np.arange(0.,246+dr,dr)
    u=np.zeros_like(r)
    inside=(1<r)&(r<3)
    u[inside]=np.exp(-1/(1-(r[inside]-2)**2))
    def integ(z):
        return cumulative_trapezoid(z,dx=dr,initial=0.)
    def poisson(z):
        # Avoid subtracting nearly equal long integrals in the exterior.
        w=integ(z)
        x=r[:len(z)]
        return integ(x*z)+x*(w[-1]-w)
    V=poisson(u)
    U=integ(u)
    a=2*V[-1]**2/pi
    H=pi*a/2
    A=np.minimum(1,np.maximum(0,r-4))
    old=None
    for t in [12,20,45,100,120]:
        n=int((t+4)/dr)
        z=r[:n]
        m=int(t/dr)
        j=np.arange(n)
        P=(U[j+m]-U[abs(j-m)])/2
        W=V[:n]-(V[j+m]+np.sign(j-m)*V[abs(j-m)])/2
        G=poisson(P)
        assert abs(dr*np.dot(V[:n],P)-H)<1e-10
        assert abs(G[-1]-t*V[-1])<1.e-9
        eta=A[:n]
        h=eta*W
        g=eta*G
        mean=dr*(np.dot(h,W)+np.dot(g,P))
        # A linear outer cutoff occupying radial width R=t^3.
        E=np.dot(np.diff(g),np.diff(g))/dr
        E2=dr*np.dot(g,P)+dr*np.sum(G[(z>4)&(z<5)]**2)+dr*(G[4096]**2+G[5120]**2)/2
        assert abs(E-E2)<1e-6
        var=(pi/2)*(dr*np.dot(h,h)+E+G[-1]**2/t**3)
        exponent=mean**2/(8*var)
        if old:
            dt=t-old[0]
            assert abs((mean-old[1])/dt-2*H)<1.e-7
            if t==120:
                # Finite t and a finite inner cutoff leave a subleading term.
                assert abs((exponent-old[2])/dt/(a/4)-1)<.01
        old=(t,mean,exponent)
    for k in (.05,.2,.5,1,3,8):
        occ=1/np.expm1(2*pi*k)
        y=-2*sqrt(occ*(1+occ))/(1+2*occ)
        w=(sqrt(1+occ)+sqrt(occ)*y)**2+(sqrt(occ)+sqrt(1+occ)*y)**2
        assert abs(w-np.tanh(pi*k))<1e-13
    for d in (.5,1.,2.):
        for t in (4.,7.,10.):
            mu=(1/np.tanh((d+t)/2)+1/np.tanh((d-t)/2))/(16*pi**2*np.sinh(d))
            assert abs(mu-1/(8*pi**2*(np.cosh(d)-np.cosh(t))))<2e-15

if __name__=='__main__':
    shell_checks()
    print('C13-14: shell integrals and exterior cutoff, two quadratures, thermal covariance passed.')
