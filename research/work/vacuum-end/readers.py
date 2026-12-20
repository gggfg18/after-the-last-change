"""Finite real smooth windows, Fourier variance check and independent comparisons.
Dimensionless time x=h(t-T). No field at a point is sampled by itself."""
from pathlib import Path
from math import pi,sqrt,exp,log1p,ceil,cosh,sinh
import json
import numpy as np
from scipy.special import gammainc,ndtr,roots_legendre
from scipy.linalg import eigh
from scipy.integrate import quad
base=Path(__file__).resolve().parent
def frequencies(u):
    y=np.abs(u)
    return np.divide(y,np.tanh(np.pi*y),out=np.full_like(y,1/np.pi),where=y!=0)
def bound(T):
    a=2/np.expm1(2*T)
    return a*(1+pi*(1+a))
def PC(delta,n=1):
    assert 0<delta<1
    r=1-delta
    z=-log1p(-delta)/delta
    if n==1:
        return .5+ndtr(sqrt(z))-ndtr(sqrt(r*z))
    return .5+.5*(gammainc(n/2,n*z/2)-gammainc(n/2,n*z*r/2))
def count(d):
    lo=1;hi=1
    while PC(d,hi)<.9:hi*=2
    while lo<hi:
        mid=(lo+hi)//2
        if PC(d,mid)>=.9:hi=mid
        else:lo=mid+1
    assert PC(d,hi)>=.9 and PC(d,hi-1)<.9
    return hi
def bump(x,width=2.):
    z=x/width
    return np.where((z>0)&(z<1),np.exp(4-1/np.maximum(z*(1-z),.0001)),0.)
def lag(x):
    return .25/(np.sinh(.5*x)**2)
def window(T,L=96,N=65536):
    x=np.arange(N)*(L/N)
    f=bump(x)
    u=np.fft.fftfreq(N,L/N)*2*np.pi
    W=frequencies(u)
    V=np.sum(abs(np.fft.fft(f))**2*(1+u*u)*W)
    diff=np.sum(abs(np.fft.fft(f/np.sinh(T+x)))**2*W)
    return float(diff/V)
def quadrature(T):
    t,w=roots_legendre(300);x=t+1
    w=w*bump(x)
    v=w/np.sinh(T+x)
    # Independent Gauss-Legendre integration of the Fourier transform and frequency.
    u,k=roots_legendre(600)
    u=(1+u)*80
    F=np.exp(1j*u[:,None]*x)
    W=frequencies(u)
    return (k*W)@abs(F@v)**2/((k*(1+u*u)*W)@abs(F@w)**2)
def many(T,n=8,N=32768,L=64.):
    # Staggered disjoint supports; all strict timelike separations commute.
    x=np.arange(N)*L/N
    u=np.fft.fftfreq(N,L/N)*2*np.pi
    W=frequencies(u)
    f=bump(x-2.3*np.arange(n)[:,None])
    a=np.fft.fft(f);b=np.fft.fft(f/np.sinh(T+x))
    A=((a*(1+u*u)*W)@a.conj().T).real
    D=((b*W)@b.conj().T).real
    q=eigh(D,A,eigvals_only=True)
    assert q.min()>-1e-13 and q.sum()<bound(T)
    return list(q)
def finite_identity(T):
    # Use three disjoint windows; compare direct integration with three separable weights.
    u,w=roots_legendre(92)
    w*=bump(u+1)
    w/=sum(w)
    win=[T+(u+1)*.2+t for t in [0.,.7,1.5]]
    def pair(i,j):
        a,b=win[i],win[j]
        s=a[:,None]-b
        q=lag(s)
        g=(q*q+q/(6*np.sinh(a[:,None])*np.sinh(b)))/(2*pi*pi)
        terms=(w*np.exp(a))@g@(w*np.exp(-b))+(w*np.exp(-a))@g@(w*np.exp(b))-2*w@g@w
        val=6*(2*pi*pi*terms-w@q@w)
        exact=(w@(1/np.sinh(a)))*(w@(1/np.sinh(b)))
        assert abs(val-exact)<3e-12
        return val
    a,b,c=pair(0,1),pair(0,2),pair(1,2)
    return float(abs(a*b/c-(w@(1/np.sinh(win[0])))**2))
def read():
    rows=[]
    for T in (1.5,2.,2.5,3.,3.5,4.,4.5,5.,6.):
        d=window(T)
        d2=quadrature(T)
        v=bound(T)
        assert abs(d/d2-1)<1e-9
        P=PC(d)
        b=v/sqrt(32*(1-v))
        assert P-.5<=b
        n=count(d)
        rows.append(dict(T=T,delta=d,PC=P,bound=b,trace=v,n=n,
            ratio_err=abs(d/d2-1),normal_limit=d*d*n,window_error=finite_identity(T)))
        print('%3.1f   %.9g    %.10g    %d    %.7g   %.3g'%(T,d,P,n,b,abs(d/d2-1)))
    ev=many(2.)
    print("trace check with 8 windows",sum(ev),'asymptotic constant',rows[-1]['delta']*exp(12.))
    assert abs(rows[-1]['normal_limit']-13.139)<.01
    return dict(rows=rows,whitened=ev)
if __name__=='__main__':
    (base/'windows.json').write_text(json.dumps(read(),indent=2),'utf8')
