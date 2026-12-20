"""Finite cross-checks of D1-D8. Units beta=hbar=1. No random external input."""
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import logsumexp
from math import pi,log,sqrt,asin,sin
rng=np.random.default_rng(732)
def binary(g,v):
    lo=(1-sqrt(1-v*v))/2
    def kernel(a):
        d=2/g*asin(min(1.,v/(2*sqrt(a*(1-a)))))
        return a*d+np.log1p(a*np.expm1(-d)),d
    z=minimize_scalar(lambda a:kernel(a)[0],bounds=(lo,.5),method='bounded',options={'xatol':1e-14})
    a=min([lo,z.x,.5],key=lambda q:kernel(q)[0])
    val,d=kernel(a)
    return val,a,d
def randomunitary(n):
    return np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]
def norm(x):return .5*abs(np.linalg.eigvalsh(x)).sum()
if __name__=='__main__':
    for j in range(220):
        g=rng.uniform(.15,3)
        n=rng.integers(2,12)
        w,r=rng.dirichlet(np.ones(n),2)
        if j%3==0:r[-1]=0;r/=r.sum()
        x=randomunitary(n)
        u=w**(1j*g)
        P=r[:,None]*abs(x.T)**2
        Y=np.log(np.where(r==0,1,r))[:,None]-np.log(w)
        D=np.sum(P*Y)
        rho=(x*r)@x.conj().T
        V=0
        for k in range(3):
            z=(x[:,k::3]*r[k::3])@x[:,k::3].conj().T
            V+=norm(z-u[:,None]*z*u.conj())
        assert V**2<=1-abs(np.sum(P*np.exp(1j*g*Y)))**2+1e-12
        assert D+1e-11>=np.sum(P*(Y+np.expm1(-Y)))
        assert D>=binary(g,V)[0]-2e-10
    for m in range(2,14):
        for g in (.27,1.,3.8,20.):
            E=2*pi*np.arange(m)/(g*m)
            X=np.fft.fft(np.eye(m),norm='ortho')
            w=np.exp(-E-logsumexp(-E))
            prices=E.mean()+logsumexp(-E)-log(m)
            assert abs(prices-log(np.sinh(pi/g)/(m*np.sinh(pi/(m*g)))))<1e-11
            if m==2:assert abs(prices-binary(g,1.)[0])<1e-11
            for k in range(m):
                rot=np.exp(-1j*g*E*k)
                A=abs(X.conj().T@(rot[:,None]*X))**2
                assert np.max(abs(A-np.roll(np.eye(m),k,axis=0)))<1e-11
            assert abs(-np.log(w).mean()-prices-log(m))<1e-11
    for g in (.25,.7,1,2,10):
        for v in (.25,.5,.9,1.):
            value,a,d=binary(g,v)
            assert abs(v-2*sqrt(a*(1-a))*sin(g*d/2))<2e-10
            assert value>=-1e-13
            if g==1:print(f'g=1; V={v:.2f}, conditional cost={value:.8f}, a={a:.7f}, gap={d:.7f}')
            # Independent convex-dual sampled check, support and lower bound at 20001 points.
            if v<1:
                b=np.log1p(a*np.expm1(-d))
                y=np.array([b,b+d])
                v0=np.array([1-a,a])@np.exp(1j*g*y)
                unit=v0/abs(v0)
                proj=lambda y:(np.exp(1j*g*y)*unit.conjugate()).real
                f=lambda y:y+np.expm1(-y)
                lam=-(f(y[1])-f(y[0]))/(proj(y[1])-proj(y[0]))
                assert lam>0
                P=2*pi/g
                base=log(-np.expm1(-P)/P)
                Y=np.linspace(base,base+P,20001)
                assert min(f(Y)+lam*(proj(Y)-abs(v0)))>=value-2e-8
    print('D: 220 noncommuting examples; 48 optimal cycles; 15 sampled dual lower envelopes OK.')
