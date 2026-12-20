"""Independent checks for F, G, H, I, J and K. Only K uses exact arithmetic throughout."""
from math import factorial,exp,log,log1p,sqrt,sinh,cosh
from fractions import Fraction as F
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
def exact_example():
    z,n=1950,100
    p=F(19,20)
    a=p*F(z+1,z)**n
    low=p*z**99*(1+(z-1)*(a-1))
    r=F(9999,10000);q=F(1,1941);rho=1940
    Z=(rho**100-1)//(rho-1)
    pi=[r]+[(1-r)*rho**i/Z for i in range(n)]
    k=q*pi[1]/r
    assert sum(pi)==1 and pi[0]*k==pi[1]*q
    assert all(pi[i]*(1-q)==pi[i+1]*q for i in range(1,n))
    assert sum(F(10**j,factorial(j)) for j in range(20))>20000
    assert F(2**99,20000**10)<F(1,10**8)
    ok=r*(1-F(1,20000))*(1-q)**99*(1-F(1,10**8))
    T=10/k+200
    B=2*q*(1-r)*T
    assert ok>F(95011,100000)
    assert 467*10**323<low<=B<622*10**324
    assert B/low<F(133,10) and 10**333<T<10**334
    print('Rational comparisons all passed. Decimal display only:')
    print('P >=',float(ok),'B lower / 1e325',float(low/10**325),'B upper / 1e326',float(B/10**326))
    print('ratio <=',float(B/low),'time / 1e333',float(T/10**333))

def transfer():
    rng=np.random.default_rng(4242)
    for _ in range(35):
        x,y=np.sort(rng.uniform(.001,.999,2))
        d=y-x;c=min(x,1-y)/2
        budget=rng.uniform(.01,.1)
        H=max(d/c,2*d*d/(c*budget))*1.01
        v=d/H;a=c+v/2;b=c-v/2
        def rhs(t,p):
            w=x+v*t
            up=a/(1-w);down=b/w
            assert 0<min(up,down) and max(up,down)<=1
            net=p[0]*up-p[1]*down
            return -net,net,net*log((p[0]*up)/(p[1]*down))
        result=solve_ivp(rhs,(0,H),[1-x,x,0],rtol=2e-10,atol=1e-12,method='Radau')
        assert result.success
        assert abs(result.y[1,-1]-y)<1e-8 and abs(result.y[2,-1]-d*log(a/b))<1e-8
        assert d*log(a/b)<budget
    print('35 two-state transfers verified by independent integration')

def programs():
    # Finite toy parameters. Exact masses at every preparation in both three-phase graphs.
    checks=0
    for n in [2,3,6,9,11,24,40]:
      b=F(1,64)
      for R in [2,7,n**4]:
        eta=b/(2*R**n)
        for direction in [1,-1]:
          for r in [0,1,2]:
            w=[eta]*3;reserve=[b]*3
            for j in range(1,n+1):
                i=(r+(j-1)*direction)%3;k=(r+j*direction)%3
                assert i!=k and w[i]==R**(j-1)*eta
                reserve[k]+=w[k]-R*w[i];w[k]=R*w[i]
                assert reserve[k]>0 and w[k]<=b/2 and w[k]/R==w[i]
                assert [a+d for a,d in zip(w,reserve)]==[b+eta]*3
                checks+=1
          w=[eta,b/2,b/2]
          for j in range(1,n+1):
            i=(j-1)*direction%3;k=j*direction%3;m=3-i-k
            assert w[i]==R**(j-1)*eta
            w[m]+=w[k]-R*w[i];w[k]=R*w[i]
            assert min(w)>0 and sum(w)==b+eta and w[k]/R==w[i]
            checks+=1
        L=3*log(n)
        exact=(exp(-L/R)-exp(-L))/(1-1/R)
        # no jump or 1 good jump; extra jumps sent to a cemetery state
        mat=np.array([[-1.,1.,0],[0.,-1/R,1/R],[0.,0.,0.]])
        assert abs(expm(mat*L)[0,1]-exact)<2e-12
        assert exact**n>=1-n*(exp(-L)+L/R)-1e-10
    print(checks,'exact phase-gate checks and 21 single-window survival laws')

def floor():
    rng=np.random.default_rng(652)
    for m in range(2,9):
      for trial in range(12):
        c=rng.uniform(1,3)
        w=c**np.arange(m);z=np.cumsum(w/w.sum())
        p=rng.dirichlet(.3*np.ones(m))
        alpha=min(np.cumsum(np.sort(p))/z)
        assert z[1]>=2/(m*c**(m-2))-1e-12
        for t in range(14):
            q=rng.uniform(size=(m,m));q=np.triu(q,1);q=q+q.T
            q*=rng.uniform(1,c,(m,m))
            q-=np.diag(q.sum(axis=1))
            p=p@expm(q*rng.uniform(.001,1))
            assert np.min(np.cumsum(np.sort(p))-alpha*z)>=-2e-12
    print('1176 finite directed rate steps checked')

def budget():
    # Test (H3) for a genuinely nonstationary chain by solving for the weighted endpoint distribution.
    rng=np.random.default_rng(117)
    err=0.
    for _ in range(24):
        m=4
        Q=rng.uniform(.2,2,(m,m));np.fill_diagonal(Q,0)
        score=rng.uniform(-1,1,(m,m));score=(score-score.T)/2;score[0,2]=score[2,0]=0
        mask=abs(score)>0
        lam=rng.uniform(.2,1.8)
        p=rng.dirichlet(3*np.ones(m))
        def rhs(t,y):
            a,w=y[:m],y[m:2*m]
            k=Q*(1+.8*np.sin(t+Q));l=(a[:,None]*k).T/a[:,None]
            loss=k.sum(axis=1)
            dp=a@k-a*loss
            dw=w@(k*np.exp(lam*score))-w*(loss+(l*np.expm1(-lam*score)).sum(axis=1))
            return np.r_[dp,dw,a@(k*mask).sum(axis=1),w@(k*mask).sum(axis=1)]
        z=solve_ivp(rhs,(0,1.4),np.r_[p,p,0.,0.],rtol=1e-10,atol=1e-12)
        assert z.success
        err=max(err,np.max(abs(z.y[:m]-z.y[m:2*m])),np.max(abs(z.y[-2]-z.y[-1])))
    assert err<1e-7
    print('24 reverse prefix moment checks. Maximum discrepancy',err)
    for r in range(51,100):
        d=2*r/100-1
        L=log((1+d)/(1-d))
        assert abs(d*sinh(L)+1-cosh(L))<1e-12
        assert max(((l+sinh(l))*d+1-cosh(l)) for l in np.linspace(0.,10.,501))<=L*d+1e-10
    for n in (1,2,3,10,30,100,300,1000):
        for p in [.51,.7,.9,.95,.99,.999]:
            k=-log(p);z=n/k;lam=log(z)
            sharp=log(p)+lam*(n-1)-(z-1)*(k-n*log1p(1/z))
            assert np.isfinite(sharp)
    print('49 optimized exponents and 48 sharp endpoint evaluations checked')

if __name__=='__main__':
    exact_example();transfer();programs();floor();budget()
