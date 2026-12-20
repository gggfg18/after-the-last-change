"""Exact B7 certificate and independent finite path/spectral checks for B1-B8."""
from fractions import Fraction as F
from math import factorial, comb, isqrt


def exp_bounds(t, m=52):
    assert 0 < t < m+2
    a = sum(t**i/factorial(i) for i in range(m+1))
    b = a+t**(m+1)/factorial(m+1)/(1-t/(m+2))
    return a,b


def certificate():
    n=100
    p=F(19,20)
    z=F('114.877')
    assert exp_bounds((1-p)*z-1)[1] < z
    assert exp_bounds(F('0.0512933'))[0]*p>1
    assert p*z/F('0.0512933') > F('2127.62')
    L=10**328
    x=F('0.00051824832900')
    pp=(1+x)**-99
    w=x**99*(1-x)/2/(1-x**100)
    theta=F('0.04166')
    d=1-theta
    bmu=F('0.0512932')
    assert exp_bounds(bmu)[1]*p<1
    mu=bmu/L
    r=theta*mu/d
    j=d*r
    b=r/(w*(1-r))
    g=1/(1+b/(1-x))
    T=2128*L
    assert g>F('0.9999918')
    y=F('0.9999918')*r*T
    qlow=d*(1-1/exp_bounds(y)[0])
    assert qlow>p
    assert pp*(1-n*j/qlow)>p
    assert F(2128)/F('2127.62')<F('1.00018')
    print('B7 exact ratios: 2127.62 < T_min/L <= 2128, first by T >',float(qlow))
    print('B7 exact, reliability margin >',float(pp*(1-n*j/qlow)-p),'and e^(-mu L)>',float(1/exp_bounds(bmu)[1]))


def fourier_certificate():
    # Machin: pi = 16 arctan(1/5)-4 arctan(1/239), alternating Taylor enclosure.
    def atan(x,n):
        return sum((-1)**k*x**(2*k+1)/(2*k+1) for k in range(n))
    def roots(t):
        s=10**12
        m=isqrt(t.numerator*s*s//t.denominator)
        return F(m,s),F(m+1,s)
    pl=F('3.14159');pu=F('3.14160')
    assert pl<16*atan(F(1,5),10)-4*atan(F(1,239),11)
    assert 16*atan(F(1,5),11)-4*atan(F(1,239),10)<pu
    assert exp_bounds(F('0.2'))[1] < F(11,9)<exp_bounds(F('0.20068'))[0]
    m=32
    a=sum(F(comb(2*j,j),4**j*(4*j+1))/roots(F(4*j+1))[0] for j in range(m+1))
    hi=2*(a+1/(8*roots(F(3))[0]*m))/(pl*roots(pl)[0])
    assert hi<F('0.3895')
    rem=sum(F(factorial(3)*8**j,factorial(j))/(pl/2)**(4-j) for j in range(4))
    lo=30/(pu**3*roots(pu)[1])-rem/(2*roots(pl)[0]*exp_bounds(4*pl)[0])
    assert lo>F('0.54')
    assert F('0.20068')*F('0.3895')-F('0.96')*F('0.2')**3*F('0.54')/24 == F('0.07799206')
    print('B11 rigorous Fourier bounds, C0 <=',float(hi),'C2 >=',float(lo),'10% success < 0.07799206')


def interval_certificate():
    """Enclose B14 by binomial series with strictly certified tail telescoping."""
    def a(k):return F(comb(2*k,k),4**k)
    def roots(t):
        s=10**44
        m=isqrt(t.numerator*s*s//t.denominator)
        return F(m,s),F(m+1,s)
    pl,pu=F('3.14159265358979323846264338327950288'),F('3.14159265358979323846264338327950289')
    def atan(x,n):return sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
    assert pl<16*atan(F(1,5),32)-4*atan(F(1,239),33)
    assert pu>16*atan(F(1,5),33)-4*atan(F(1,239),32)
    ll=2*sum(F(1,(2*j+1)*10**(2*j+1)) for j in range(20))
    lu=ll+F(1,10**40)
    xl,xu=ll/pu,lu/pl
    # For k>=K, f(k)=a(k)*(4k+1)^(-m+1/2)*P(1/(4k+1)).
    # Relative error checked for every argument on [0,1/(4K+1)] by squaring.
    K,N=128,17
    def mul(*vs):
        a=[F(1)]
        for v in vs:
            r=[F(0)]*(len(a)+len(v)-1)
            for i,p in enumerate(a):
                for j,q in enumerate(v):r[i+j]+=p*q
            a=r
        return a
    def poly(c,n):return [comb(n,i)*c**i for i in range(n+1)]
    def coeff(m,j):
        # Coefficients of (1+x)/(1+3x)*(1+4x)^(-m-j+1/2).
        v=[F(1)]
        for i in range(1,N+2):v.append(v[-1]*F(2-4*(m+j+i-1),i))
        b=[F(1)]
        for i in range(1,N+2):b.append(v[i]+v[i-1]-3*b[-1])
        return b
    def moment(m):
        c=[coeff(m,j) for j in range(N+1)]
        P=[]
        for j in range(N+1):
            val=(int(j==0)+sum(P[i]*c[i][j+1-i] for i in range(j)))/(4*(m+j)*F(1))
            P.append(val)
        X=4*K+1
        assert P[0]-sum(abs(p)/X**j for j,p in enumerate(P) if j)-F(1,X)>P[0]/2
        Pm=P.copy();Pm[1]-=1
        A=mul(Pm,Pm,poly(3,2),poly(4,2*m-1+2*N))
        U=[F(0)]*(N+1)
        for j,p in enumerate(P):
            for i,v in enumerate(poly(4,N-j)):U[j+i]+=p*v
        B=mul(U,U,poly(1,2))
        D=[v-(B[i] if i<len(B) else 0) for i,v in enumerate(A)]
        assert not any(D[:N+2])
        err=sum(abs(p)/X**(j-1) for j,p in enumerate(D) if j)*2/P[0]
        assert err<F(1,10**16),float(err)
        # Round each finite sum outwards to avoid growth of exact rational denominators.
        scale=10**38
        lo=hi=0
        for k in range(K):
            y=4*k+1
            v=a(k)/y**m
            r,s=roots(F(y))
            lo+=v*scale//s;hi+=v*scale//r+1
        base=a(K)*sum(p/X**j for j,p in enumerate(P))/X**(m-1)
        r,s=roots(F(X))
        lo+=base*scale//(s*(1+err))
        hi+=base*scale//(r*(1-err))+1
        return F(lo,scale),F(hi,scale)
    low=high=F()
    for j in range(10):
        m=2*j+1
        l,h=moment(m)
        if j%2:
            low-=a(m)*xu**m*h
            high-=a(m)*xl**m*l
        else:
            low+=a(m)*xl**m*l
            high+=a(m)*xu**m*h
    high+=2*xu**21 # alternating remainder
    low*=4/roots(pu)[1];high*=4/roots(pl)[0]
    assert pl**2/lu>49
    # 4/pi * sqrt(3*pi/t0) * 2/pi exp(-pi t0/2) < 3e-22.
    assert 8*roots(3*lu/2)[1]/pl**2/exp_bounds(F(49),120)[0] < F(3,10**22)
    high+=F(3,10**22)
    assert F(779442309225645905732,10**22)<low<high<F(779442309225645905736,10**22)
    print('B14 possible optimal probability x 1e22 enclosed:',low*10**22//1,high*10**22//1+1)


def finite():
    import numpy as np
    from scipy.linalg import expm, eigh
    from scipy.optimize import brentq
    from scipy.integrate import quad
    rng=np.random.default_rng(29)
    def block(pi,Q,h,T):
        # Hit bright via an auxiliary absorbing state, or kill after first exit.
        D=Q[:h,:h]
        B=Q[h:,h:]
        R=Q[:h,h:]
        X=Q.copy()
        X[h:,:h]=0.
        first=pi[:h]@expm(T*X)[:h,h:].sum(axis=1)
        last=pi[:h]@expm(T*Q)[:h,h:].sum(axis=1)
        et=pi[:h].sum()-pi[:h]@expm(T*D).sum(axis=1)
        j=pi[:h]@R.sum(axis=1)
        d=pi[:h].sum()
        assert first<=.5/np.e+1e-10 and last<=d*(1-d)+1e-10
        assert et<=d*(-np.expm1(-T*j/d))+1e-10
        L=.1*T
        hl=(pi[:h]@R)@expm(L*B).sum(axis=1)/j
        if hl>=1/np.e and et>1e-5 and et<1-1e-5:
            z=brentq(lambda z:(1-et)*z-1-np.log(z),1.,1.e9)
            assert T/L>=et*z/(-np.log(hl))-1e-8
        return first,et,hl
    def generator(pi,flow):
        Q=flow/pi[:,None]
        Q-=np.diag(Q.sum(axis=1))
        return Q
    for k in range(2,12):
        for rep in range(10):
            pi=rng.uniform(.1,1,k);pi/=pi.sum()
            F0=rng.uniform(.1,1,(k,k))
            F0=F0+F0.T
            np.fill_diagonal(F0,0)
            Q=generator(pi,F0)
            Q/=(-Q.diagonal()).max()
            for T in (.1,1.,4.,12.):
                block(pi,Q,rng.integers(1,k),T)
    f0,_,_=block(np.array([.5,.5]),np.array([[-1.,1.],[1.,-1.]]),1,1.)
    assert abs(f0-.5/np.e)<1e-12
    print('B1-B4: 400 arbitrary reversible joint chains/deadlines and two-state equality verified')
    tests=0
    for n in range(2,8):
        for x in (.26,.63,.87):
            for b in (.02,.33,2.3):
                c=x**(-np.arange(n,dtype=float))
                c/=(2*c.sum())
                w=c[0]
                mu=b*w/(1+b*w)
                # Order D_n,...,D_0,B_0
                flows=np.r_[c[::-1],b*w]
                F0=np.diag(flows,1)+np.diag(flows,-1)
                pi=F0.sum(axis=1)
                pi[-1]=1+b*w
                Q=generator(pi,F0)
                pi/=pi.sum()
                assert abs(pi[-1]-.5)<1e-12 and np.allclose(pi@Q,0)
                gamma=1/(1+b/(1-x))
                assert np.allclose(-Q.diagonal()[:-1],1.)
                T=1/mu
                first,et,hl=block(pi,Q,n+1,T)
                assert first>=.5*gamma/np.e-1e-9
                assert abs(hl-np.exp(-.1))<1e-9
                assert et>=.5*(-np.expm1(-gamma))-1e-9
                # A direct sum of path weights, classified by the last n physical sender jumps.
                P=np.eye(n+1)+Q[:-1,:-1]
                write=Q[:-1,-1]
                pre=pi[:-1]
                target=(1+x)**(1-n)
                for _ in range(25):
                    allwt=pre@np.linalg.matrix_power(P,n)@write
                    good=pre[0]*np.prod(np.diag(P,1))*write[-1]
                    assert good>=target*allwt-1e-12
                    pre=pre@P
                    tests+=1
    print('B5-B8: 54 two-component receivers, first report tests:',tests)
    # Use inverses for age moments, then integrate the log-age densities
    # and their derivatives on an independent grid.
    y=np.linspace(-35,14,6000)
    tt=np.exp(y)
    for k in range(3,13):
        for rep in range(8):
            pi=rng.uniform(.1,1,k);pi/=pi.sum()
            c=rng.uniform(.05,.3,(k,k));c+=c.T
            c[-1,:]=c[:,-1]=0.
            c[-1,0]=c[0,-1]=.2
            np.fill_diagonal(c,0)
            Q=generator(pi,c)
            h=1+rep%(k-1)
            H=-Q[h:,h:]
            a=pi[h:]/pi[h:].sum()
            root=np.sqrt(a)
            m=np.linalg.solve(H,np.ones(len(a)))
            m2=2*np.linalg.solve(H,m)
            assert abs(a@m2-2*a@(m*m))<1e-8
            assert a@(m*m)+1e-10>=(a@m)**2
            lam,V=eigh(root[:,None]*H/root[None,:])
            u=lam[:,None]*tt[None,:]
            vals=u*np.exp(-u)
            W=V*(V.T@root)[None,:]/root[:,None]
            g=W@vals
            gp=W@(vals*(1-u))
            assert abs(a@(g*g).sum(axis=1)*(y[1]-y[0])-.25)<1e-9
            assert abs(a@(gp*gp).sum(axis=1)*(y[1]-y[0])-.125)<1e-9
            assert a@g.max(axis=1)<2**(-5/4)+1e-10
            mlog=(g@y)*(y[1]-y[0])
            mlog2=(g@(y*y))*(y[1]-y[0])
            assert abs(a@(mlog2-mlog**2)-np.pi**2/6)<1e-9
    assert .08437<2**(-5/4)*np.log(11/9)<.0844
    assert .07369<(2/11)*(11/9)**(-9/2)<.07370
    print('B9-B10: 80 multi-state age tests and 10% interval checks passed.')
    b=quad(lambda t: 2*abs(np.sin(t*np.log(11/9)/2))/t*np.sqrt(np.pi*t/np.sinh(np.pi*t))/np.pi,0,40)[0]
    assert .077944<b<.077945
    print('B11: log error identity verified on 80 chains, Fourier integral to 40 =',b)


if __name__=='__main__':
    certificate()
    fourier_certificate()
    interval_certificate()
    finite()
