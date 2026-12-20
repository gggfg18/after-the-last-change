"""A: exact certificate, survival at a directed report, first-report accuracy."""
from fractions import Fraction as F
from math import factorial
import numpy as np
from scipy.linalg import expm

def exp_bounds(x):
    assert F(0) < x < 10
    s=sum(x**j/factorial(j) for j in range(61))
    return s,s+x**61/factorial(61)/(1-x/62)

def certify():
    p=q=F(19,20)
    lo=F("2.0565016")
    hi=F("2.0565017")
    assert exp_bounds(2*lo)[1]*(1-q)<(1+lo)
    assert exp_bounds(2*hi)[0]*(1-q)>(1+hi)
    xl=F("0.00051824832900874")
    xh=F("0.00051824832900875")
    assert (1+xl)**99*p<1<(1+xh)**99*p
    assert xh/(1+xh)*exp_bounds(2*hi)[1] < (1+2*hi)
    lower=2*lo/xh**99
    x=F("0.00051824832900")
    w=x**99*(1-x)/2/(1-x**100)
    r=w/(2*(1-w))
    assert (1-r*99/q)/(1+x)**99>p
    upper=hi/(w*(1-x))
    assert F("7.497")*10**325<lower<upper<F("7.506")*10**325
    assert F(7506,7497)<F("1.00121")
    print("A8 rational inequalities passed. B / 1e325",float(lower/10**325),float(upper/10**325))

def survival(x):
    return (1+x)*np.exp(-2*x)

def directed_checks():
    # Balance permits a different parallel pair in each direction. These
    # nonnegative oriented rates have a matching reverse in C.T.
    rng=np.random.default_rng(244)
    for d in (2,4,7):
        for j in range(20):
            pi=rng.uniform(.01,1,d)
            pi/=pi.sum()
            C=rng.exponential(1,(d,d))
            np.fill_diagonal(C,0)
            if j%2==0:
                C=np.triu(C,1)
                if d>2:
                    C[0,:]=0 # a state without attempts
            R=rng.exponential(.5,(d,d))
            R+=R.T.copy()
            np.fill_diagonal(R,0)
            K=(C+C.T+R)/pi[:,None]
            K-=np.diag(K.sum(axis=1))
            Q=K-C/pi[:,None]
            G=K-(C+C.T)/pi[:,None]
            rev=np.block([[G,(C+C.T)/pi[:,None]],[np.zeros((d,d)),G]])
            one=np.ones(d)
            for x in (.05,.4,1.,2.1,4.):
                T=x/C.sum()
                S=pi@expm(T*Q)@one
                P=pi@expm(T*rev)[:d,:]
                p0,p1=P[:d]@one,P[d:]@one
                assert S+2e-11>=p0+p1/2>=survival(x)-2e-11
    # Exact equality model.
    for x in (.05,.4,1.,2.1,4.):
        Q=np.array([[-1.,0.],[1.,-1.]])
        assert abs(expm(2*x*Q).sum()/2-survival(x))<1e-12
    print("A2-A3: 300 directed survival cases, 5 equality checks passed.")

def report_chain(n,x):
    # Track consecutive jumps to the left while an initial report is pending.
    c=x**(-np.arange(n,dtype=float))
    c/=2*c.sum()
    w=c[0]
    A=1/(2*(1-w))
    pi=A*(np.r_[0,c]+np.r_[c,0])
    pi[0]=.5
    lam=A*(np.diag(c,1)+np.diag(c,-1))/pi[:,None]
    assert abs(pi.sum()-1)<1e-13
    assert np.allclose(lam.sum(axis=1),np.r_[2*A*w,np.ones(n)])
    assert np.allclose(pi@lam,pi*lam.sum(axis=1))
    d=(n+1)*n
    Q=np.zeros((d+2,d+2))
    for i in range(n+1):
        for b in range(n):
            u=i*n+b
            for j in range(n+1):
                if lam[i,j]==0: continue
                if j==0:
                    v=d+int(b+1==n)
                else:
                    v=j*n+(min(n-1,b+1) if j<i else 0)
                Q[u,v]+=lam[i,j]
                Q[u,u]-=lam[i,j]
    initial=np.zeros(d+2)
    initial[:d:n]=pi
    true=(1+x)**(1-n)
    rate=A*w
    for s in (.2,.55,1.5,2.2,3.):
        law=initial@expm((s/rate)*Q)
        q=law[-2:].sum()
        assert abs(law.sum()-1)<1e-8
        assert survival(s)-1e-8<=1-q<=survival(s*(1-x))+1e-8
        assert law[-1]>=true*(q-rate*(n-1))-1e-8

def entropy_bound():
    """A10: evaluate the lower Riemann sum with directed rational bounds."""
    def ln(x):
        # For x>1 integrate the geometric series of 2/(1-v^2).
        t=(x-1)/(x+1)
        assert 0<t<1
        term=t
        s=0
        for j in range(24):
            s+=2*term/(2*j+1)
            term*=t*t
        return s,s+2*term/(49*(1-t*t))
    choices=[F(2,5),F(3,5),F(1),F(2),F(4)]
    numer={d:ln(1+d)[0] for d in choices}
    z0=F(977,1000)
    delta=F(19,10000)
    scale=10**7
    lower=0
    for j in range(1,501):
        v=F(1,20)+j*delta
        val=max([F(1)]+[numer[d]/ln((1+d*v)/z0)[1] for d in choices])
        lower+=int(scale*val)
    total=lower*delta/scale
    assert total>F('2.109')
    assert F('2.0565016')/z0>F('2.104')
    print('A10: lower Riemann sum >', float(total))

def simultaneous_bound():
    """A11: common test, integer tenth roots and outward rounding."""
    p=F(9545,10000)
    total=0; cumulative=0; z=0
    for j in range(1,951):
        a,b=0,200000
        scale=10**40*1000**7
        while b-a>1:
            c=(a+b)//2
            if c**10*(993-j)**7<=scale:a=c
            else:b=c
        assert a**10*(993-j)**7<=scale<b**10*(993-j)**7
        v=F(a,25000)
        total+=v/1000
        cumulative+=v*v/1000
        assert cumulative<2
        # Bound exp(cumulative) above by 21 terms plus geometric remainder.
        t=1; y=1
        for k in range(1,21):
            t=t*cumulative/k
            y+=t
        y+=t*cumulative/21/(1-cumulative/22)
        rounded=F(int(y*10**10)+1,10**10)
        z+=rounded/1000
    z+=rounded/20
    assert total>F('0.4')*F('2.03336') and z<F('1.31658')
    assert exp_bounds(total**2/(p*F('2.155')))[0]>z/p
    assert F('2.0565016')/p>F('2.154')
    print('A11: rational bounds on the simultaneous test passed.')

if __name__=="__main__":
    certify()
    entropy_bound()
    simultaneous_bound()
    directed_checks()
    for n in range(2,7):
        for x in (.18,.32,.53):
            report_chain(n,x)
    print("A4-A7: 75 end-to-end first-report and validity checks passed.")
