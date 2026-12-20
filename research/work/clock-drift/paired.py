"""P1–P8: rational envelope checks, direct physical-field integration, and
high-precision tests of matched curves. The finite tests do not replace proofs."""
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from math import sqrt, log
from itertools import combinations, product
from scipy.integrate import solve_ivp
import numpy as np

getcontext().prec=56


def bounds():
    tiny=F('0.03'); lo=F('.999'); hi=F('1.001')
    assert F('1.045')**2<F('1.10') and 1/F('1.045')**2>F('.91')
    def bp2(a):return 4*a*a*(1+a**4)
    assert bp2(F('1.045'))<F('3.1')**2 and bp2(1/F('1.045'))>F('2.58')**2
    assert 2+6*F('1.045')**4<10
    V=F('2.2')
    assert 1/(1-V*tiny**2/6)<hi
    assert V*tiny**2*hi/2<F('.001')
    assert V*hi/3<F('.735')
    assert 2*(F('3.1')*tiny+F('1.1'))*hi<F('2.4')
    assert hi/lo*F('.735')<F('.74')
    assert hi*(F('.8')/lo+(F('.735')*tiny/lo)**2)<F('.81')
    I3min=F('.91')*lo**2; I3max=F('1.10')*hi**2
    assert I3min>F('.908') and I3max<F('1.103')
    term=2*F('1.1')*hi*F('.74')*tiny
    assert 3*(F('2.58')*lo**2-term)/(4*I3max)>F('1.71')
    assert 3*(F('3.10')*hi**2+term)/(4*I3min)<F('2.62')
    assert (10*hi**2+4*F('3.1')*hi*F('.023')+2*F('1.1')*(hi*F('.8')+F('.023')**2))/5<F('2.5')
    a=F('1.005')
    assert (F('.91')+1/F('.91'))/2<a and (F('1.10')+1/F('1.10'))/2<a
    assert 12*a*a-4<F('8.2')
    D1=F('8.2')*hi+a*F('.74')
    D2=F('8.2')*hi+2*F('8.2')*tiny**2*F('.74')+a*F('.81')
    assert a*hi+tiny**2*D1<F('1.015') and lo-tiny**2*a*F('.74')>F('.998')
    assert 2*D1+D2<27
    assert I3min/(a*hi**3*F('1.015'))>F('.88') and I3max/(lo**3*F('.998'))<F('1.12')
    assert F('1.71')-tiny*(F('8.2')+3*F('.74')/lo+27/F('.998'))>F('.58')
    assert F('.58')*F('.88')>F('.5')
    assert 2*a*hi*F('1.015')<F('2.05')
    assert lo**4*F('.18')/50>F('.0035')
    assert F('.88')*F('.9')*lo**2/6>F('.13')
    assert F('1.12')*4*(a*hi*tiny)**2/6<F('.00070')
    assert F('4.02')*F('.0008')<F('.0035')
    assert F('.70')*F('4.02')/(1-F('.1')*F('1.00402'))<F('3.14')
    assert F('2.5')/(F('.908')/3)+F('2.62')**2<16
    print('P2–P4 rational envelope checks passed')


def read(sig,m1,m2):
    # Integrate phi itself, not the rescaled equation in the analytic proof.
    def eq(t,X):
        a,x,p,y,q=X
        da=sig*sqrt(1+a**4)
        return [da,p,-2*da*p/a-(m1+2)*a*a*x,q,-2*da*q/a-(m2+2)*a*a*y]
    sol=solve_ivp(eq,(0.,.03),[1,0,1,0,1],method='DOP853',atol=1e-15,rtol=1e-13,dense_output=True,max_step=.001)
    assert sol.success
    def run(t):
        a,x,_,y,_=sol.sol(t)
        r=a**-4
        freq=r**.75/(1+r)
        return np.array([3.7*x/freq,.125*y/freq])
    return run


def sign_test():
    def test(pair):
        x,y=pair
        r=x*y
        p=r/r[-1];L=np.log(y/x)
        sl=np.diff(L)/np.diff(p)
        q=(p[1]-p[0])/(p[2]-p[0])
        J=L[1]-(1-q)*L[0]-q*L[2]
        return np.sign(abs(sl[1])-abs(sl[0])),np.sign(-J*(L[2]-L[0]))
    count=noisy=0
    for sig in (-1,1):
        for m1,m2 in combinations([-2,-.7,0,.2,.9,2],2):
            run=read(sig,m1,m2)
            for ts in combinations([.002,.006,.009,.013,.019,.025,.03],3):
                data=run(np.array(ts))
                assert test(data)==(sig,sig)
                assert test(data[::-1])==(sig,sig)
                count+=2
            data=run(np.array([.003,.02,.03]))
            prod=data[0]*data[1];p=prod/prod[-1]
            assert p[0]<.1 and .4<p[1]<.6
            for signs in product((-1.,1.),repeat=6):
                obs=data*(1+np.array(signs).reshape(2,3)*.0008*(m2-m1)*.03**3)
                assert test(obs)[1]==sig
                noisy+=1
    print('P1 and P3: %d triples, %d extreme amplitude perturbations'%(count,noisy))


class Branch:
    def __init__(self,sigma,gap,n=23):
        self.s=sigma
        self.gap=D(gap)
        # Ordinary coefficients for b''=2+6b^2 and y''=-mu*b*y.
        b=[D(1),D(sigma)*2*D(2).sqrt()]
        for k in range(n):
            b.append((D(2 if k==0 else 0)+6*sum(b[i]*b[k-i] for i in range(k+1)))/((k+1)*(k+2)))
        def z(mu):
            Y=[D(0),D(1)]
            for k in range(n):
                Y.append(-mu*sum(b[i]*Y[k-i] for i in range(k+1))/((k+1)*(k+2)))
            return Y[1:]
        self.z1=z(-self.gap/2)
        self.z2=z(self.gap/2)
        self.A=[val if k%2==0 else D(0) for k,val in enumerate(b)]

    @staticmethod
    def poly(cs,t):
        p=d=D(0)
        for a in cs[::-1]:d,p=d*t+p,p*t+a
        return p,d

    def vals(self,t):
        z1,d1=self.poly(self.z1,t)
        z2,d2=self.poly(self.z2,t)
        return z1,z2,d1,d2

    def l(self,t):
        x,y,dx,dy=self.vals(t)
        return (y/x).ln(),dy/y-dx/x

    def U(self,t,k):
        x,y,dx,dy=self.vals(t)
        A,dA=self.poly(self.A,t) if k is None else (1+self.s*k*t,self.s*k)
        z=(x*y).sqrt()
        return t*A*z, (A+t*dA+t*A*(dx/x+dy/y)/2)*z

    def warp(self,t):
        x,y,_,_=self.vals(t)
        return (-6*(y/x).ln()/self.gap).sqrt()/(t*(x*y).sqrt())


def inverse(fun,t,target):
    for _ in range(8):
        x,dx=fun(t)
        t-=(x-target)/dx
    return t


def match():
    a=Branch(1,'.5')
    b=Branch(-1,'2')
    r=D('.5')
    def phi(t):
        return inverse(b.l,t*r,a.l(t)[0])
    def amplitude(t):
        f=D(1)
        for _ in range(35):
            if t<D('1e-11'):break
            u=phi(t)
            f*=u*b.vals(u)[0]/(r*t*a.vals(t)[0])
            t=u
        return f*(1+t*(1+r)/(D(2).sqrt()*(1-r)))
    for t in map(D,['.0001','.008','.02','.03']):
        u=phi(t)
        for j in range(2):
            x=t*a.vals(t)[j]*amplitude(t)
            y=u*b.vals(u)[j]*amplitude(u)/r
            assert abs(x/y-1)<D('1e-18')
        c=Branch(-1,'.5')
        v=inverse(c.l,t,a.l(t)[0])
        for j in range(2):
            x=t*a.vals(t)[j]*a.warp(t)
            y=v*c.vals(v)[j]*c.warp(v)
            assert abs(x/y-1)<D('1e-36')
    print('P5: two simultaneous signals matched by both analytic constructions')


def asymptotic():
    g=D(1); rt=D(2).sqrt()
    for k in (None,D('.35')):
        vals=[]
        for d in map(D,['.01','.001','.00001']):
            a=Branch(1,g);b=Branch(-1,g*(1+2*rt*d))
            coeff=(rt-2*(k or 0))*g
            e=-2*coeff*d**3/81
            sup=abs(e)
            for i in range(1,31):
                q=D(i)/30
                s=inverse(lambda t:a.U(t,k),q*d,q*a.U(d,k)[0])
                t=inverse(lambda t:b.U(t,k),q*d,q*b.U(d,k)[0])
                sup=max(sup,abs(a.l(s)[0]-b.l(t)[0]+e))
            vals.append(float(((sup/4).exp()-1)/(d**3*coeff/162)))
        assert abs(vals[-1]-1)<.005
        print('P6–P7: ratio of common-record noise to leading term, k =',k,vals)


def calibration():
    rt=D(2).sqrt()
    for sig,gap,k in product((-1,1),map(D,['.5','4']),map(D,['-2.2','0','.4','1.8'])):
        true=(sig*rt-2*k)/gap.sqrt()
        b=Branch(sig,gap)
        for step in map(D,['.22','1e-8']):
            errs=[]
            for T in map(D,['1e-4','1e-7']):
                ts=[T*(1-j*step) for j in (2,1,0)]
                L=[b.l(t)[0] for t in ts]
                R=[D('30.1')*b.U(t,sig*k)[0]**2 for t in ts]
                def slope(a,i,j):return (a[j]-a[i])/(R[j]-R[i])
                Q=[r*r.sqrt() for r in R]
                a=slope(L,0,2)
                obs=(slope(L,1,2)-slope(L,0,1))/(slope(Q,1,2)-slope(Q,0,1))/(a*(6*abs(a)).sqrt())
                errs.append(abs(obs-true))
            assert errs[-1]<errs[0]/100 and errs[-1]<D('5e-5')
    print("P8: 32 tests of calibrated drift, including nearly coincident triples")


if __name__=='__main__':
    bounds()
    sign_test()
    match()
    asymptotic()
    calibration()
