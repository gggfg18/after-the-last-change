"""Finite checks of B1-B15. The asymptotic claims use the analytic arguments in age.md."""
import numpy as np
from fractions import Fraction as F
from math import log
from scipy.integrate import quad
from scipy.linalg import expm, logm, solve
from scipy.special import digamma, polygamma, gammainc


def numeric_certificate():
    # All logs bounded by the power series of twice atanh after range reduction.
    def bounds(x):
        def atan2(t):
            z=(t-1)/(t+1)
            lo=2*sum(z**(2*j+1)/(2*j+1) for j in range(34))
            return lo,lo+2*z**69/69/(1-z*z)
        if x < 1:
            a,b=bounds(1/x)
            return -b,-a
        n=0
        while x>=2:
            x/=2
            n+=1
        a,b=atan2(x)
        c,d=atan2(F(2))
        return a+n*c,b+n*d
    p=F(19,20);u=F('0.077944231')
    a,_=bounds(p/u)
    b,B=bounds((1-p)/(1-u))
    kl=4*(p*a+(1-p)*b)
    # integral D(q||u)dq from u to p
    cost=2*(p*p*a-(1-p)**2*B+u-p)
    assert kl>F('8.9188') and cost>F('2.7838')
    print("B9, rigorous lower bounds:",float(kl),float(cost))


def odd_ring():
    # Rebuild the parity-reversed chain and check equality of the actual path weights.
    for n in [3,6,10,17]:
        m=n+1
        Q=np.zeros((2*m,2*m))
        for j in range(2*m):
            d,i=divmod(j,m)
            Q[j,d*m+(i+1-2*d)%m]=1.
            if i==0: Q[j,(1-d)*m]=.5
            Q[j,j]=-Q[j].sum()
        tau=(np.arange(2*m)+m)%(2*m)
        assert np.allclose(Q,Q.T[np.ix_(tau,tau)]) and np.allclose(Q.sum(axis=0),0)
        ids=[i for i in range(2*m) if i%m]
        H=-Q.T[np.ix_(ids,ids)]
        kk=np.r_[1:n+1,n:0:-1]
        assert np.allclose(solve(H,np.ones(2*n)),kk)
        for t in (.2,1.,.77*n):
            assert np.allclose(1-expm(-t*H).sum(axis=1),gammainc(kk,t))
    for n in (8,40,1000,100000):
        i=np.arange(1,n+1)
        j=n+1-i
        logmeans=digamma(i)
        risk=polygamma(1,i).mean()
        assert abs(risk-((1/i).mean()+polygamma(1,n+1)))<1e-11
        even=risk+np.mean((logmeans-logmeans[::-1])**2)/4
        assert abs(even-(np.pi**2/12+risk/2))<1e-11
        for e in (.1,.25,.6):
            def hit(a):
                return (gammainc(i,a/(1-e))-gammainc(i,a/(1+e))).mean()
            # This estimator is symmetric as a function of sign, but can use the site index i.
            est=np.where(np.abs(i-j)<=(n+1)*e,2*i*j/(i+j),i)
            odd=hit(i)
            both=(hit(est)+hit(est[::-1]))/2
            assert both<=(1+e)/2+1e-12
            if n>=100000:
                assert odd>.998 and both>(1+e)/2-.008
                if e==.1:print("B4-B6 n=100000, odd/even risks, hits",risk,even,odd,both)


def ordinary():
    rng=np.random.default_rng(137)
    one=lambda n: np.ones(n)
    for case in range(36):
        n=3+case%7
        Q=rng.uniform(.05,2,(n,n))
        np.fill_diagonal(Q,0.)
        Q/=Q.sum(axis=1).max()
        Q-=np.diag(Q.sum(axis=1))
        mu=solve(Q.T+np.ones((n,n)),one(n))
        Qr=Q.T*mu[None,:]/mu[:,None]
        Q0=(Q+Qr)/2
        flows=mu[:,None]*Q
        sigma=(flows*np.log(flows/flows.T)).sum()
        costrate=(Qr*np.log(Qr/Q0)).sum(axis=1)
        assert costrate.min()>-1e-12 and mu@costrate<=sigma/4+1.e-12
        beta=mu[1:]
        theta=beta.sum()
        w=beta/theta
        l=one(n-1)
        H=-Q[1:,1:]
        Hr=-Qr[1:,1:]
        M=solve(H,l);Mr=solve(Hr,l)
        assert abs(w@M-w@Mr)<1e-11
        d_inf=w@solve(Hr,costrate[1:])
        assert abs(d_inf-(w*M)@costrate[1:])<1e-10
        assert d_inf<=M.max()*sigma/(4*theta)+1e-12
        for t in [.1,.9,5]:
            c=solve(Hr,(np.eye(n-1)-expm(-t*Hr))@costrate[1:])
            assert w@c<=sigma*t/(4*theta)+1e-12
        # The identity E[(log T)^2] uses the second derivative of Gamma(1+s) H^{-s} 1.
        def logmom(H):
            W=-logm(H)-np.euler_gamma*np.eye(n-1)
            assert np.abs(W.imag).max()<1e-10
            m=W.real@l
            m2=W.real@m+np.pi**2/6
            return m,w@(m2-m*m)
        Y,rm=logmom(Hr);Z,rp=logmom(H)
        assert abs(rm+rp+w@((Y-Z)**2)-np.pi**2/3)<2.e-10
        assert rm>=4/(np.pi*np.e)*np.exp(-sigma*M.max()/theta)
        assert abs(rm-np.pi**2/6)<=np.pi**2*np.sqrt(7*sigma*max(M.max(),Mr.max())/(60*theta))
        f=rng.uniform(0.,1.,n-1)*np.exp(2j*rng.uniform(0.,np.pi,n-1))
        m=w@(abs(f)**2)
        T=1.3
        def slope(t):return abs(-(w*np.conj(f))@H@expm(-t*H)@f)
        assert quad(slope,0,T)[0]<=m+np.sqrt(sigma*T*m/theta)+1e-10
        for omega in [3.,17.,38.]:
            L=T*(H+1j*omega*np.eye(n-1))
            z=solve(L,f-solve(L,(np.eye(n-1)-expm(-L))@f))
            rv=2*((w*np.conj(f))@z).real
            assert -1e-11<=rv<=min(m,2*(2*m+np.sqrt(sigma*T*m/theta))/(omega*T))+1.e-10
    print("B1, B2, B8, B10, B12, B13: 36 driven chains and 108 frequency checks passed.")


def ring_cost():
    for n in [3,9,15,31,70]:
        for v in (.1,.3,.5):
            p=(1+v)/2
            rho=(1+v)/(1-v)
            H=np.eye(n)-p*np.diag(np.ones(n-1),-1)-(1-p)*np.diag(np.ones(n-1),1)
            i=np.arange(1,n+1)
            u=solve(H,np.ones(n))
            c=solve(H,np.eye(n)[-1]*(1-p))
            assert np.allclose(c,(rho**i-1)/(rho**(n+1)-1))
            assert np.allclose(u,(i-(n+1)*c)/v)
            S=v*log(rho)*u.mean()*(n+1)/n
            assert S<=(n+1)**2*log(rho)/(2*n)
    # A conservative 95% finite construction, without large matrices.
    e=F(1,10);a=F(19,20);beta=(1-a)/3;v=F(1,2);n=1000000
    failure=beta+(1+e)**2/e**2/beta/n/v+F(1,2*n)
    assert 1-failure>a
    print("B11 time-cost upper order, 15 birth-death systems. Constructive 10% accuracy lower probability",float(1-failure))


def slow_edge():
    for n in [2,4,8,12,20,32]:
        i=np.arange(1,n+1,dtype=float)
        eta=n**-4
        H=np.diag(3/i)-np.diag(1/i[:-1],1)-np.diag(2/i[1:],-1)
        H[-1,-1]=2/n
        m=solve(H,np.ones(n))
        d=np.diff(np.r_[0,m])
        assert np.allclose(2*d-np.r_[d[1:],0],i)
        v=2*solve(H,m)-m*m
        assert np.allclose(H@v,(2*d**2+np.r_[d[1:],0.]**2)/i)
        # 17 times the second moment of one plus a geometric variable (6).
        assert (v<=102*i**3).all()
        # Extra killing at the upper endpoint; check the true moments and log-risk of the proposed estimator.
        H[-1,-1]+=eta/n
        wrong=solve(H,np.eye(n)[-1]*eta/n)
        assert wrong.min()>=-1e-12 and wrong.max()<=eta+1e-12
        g=solve(H,np.ones(n))
        assert (g<=m+1e-11).all()
        W=-logm(H)-np.euler_gamma*np.eye(n)
        assert np.abs(W.imag).max()<1e-9
        W=W.real
        l=W@np.ones(n)
        r=W@l+np.pi**2/6-2*np.log(m)*l+np.log(m)**2
        assert (r>=0.).all() and (r*i<25).all()
    print("B15: 6 variable-holding rings, exit probabilities and log risks passed.")


if __name__=="__main__":
    numeric_certificate()
    odd_ring()
    ordinary()
    ring_cost()
    slow_edge()
