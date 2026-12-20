"""Checks for C1-C12. Finite numerical examples only, no numerical claim for the unspecified D threshold."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import zeta

pi=math.pi
tau=pi/2
bstar=math.log(2)/pi

# C1-C2. Do not subtract two unscaled asymptotic series when taking the limit.
def deficit(n,b):
    j=np.arange(1,n+1,dtype=np.longdouble)
    r=np.longdouble(n)+b
    return float((r*r-4*np.sum(j*np.log(r/(j+b))))/r)

for b in (bstar,.4):
    vals=[deficit(n,b) for n in (50,500,5000,50000)]
    assert abs(vals[-1]-4*b)<.0002
    print("C2 normalized Jensen deficits",*[round(x,6) for x in vals],"target",round(4*b,6))

# C4-C5. Sharp cosh bound on a real entire function. For the Poisson
# integral put u=+-v^2. The tail v>1 uses v -> 1/v in the second term.
for a in (.1,.2,1.,1.4,2.5,3.):
    z=np.exp(1j*a)
    h=quad(lambda v:2*(1+v*v)*sum(1/abs(z-k*v*v)**2 for k in (-1,1)),0,1,epsabs=1e-11)[0]*z.imag/pi
    assert abs(h-math.cos(a/2)-math.sin(a/2))<2e-11
    for y in (.1,1.,5.,10.):
        assert abs(np.cos(tau*(a+1j*y)))<=math.cosh(tau*y)*(1+1e-13)
assert abs(40-math.log(math.cosh(40))-math.log(2))<1e-12

# C6-C10. Evaluate log P, with the tail of the canonical product expanded
# in powers of (s/u_j)^2; sum each degree by a binomial and Hurwitz zeta.
class Product:
    def __init__(self,D,n,b=bstar):
        self.D=D
        self.n=n
        self.b=b
        self.j=np.arange(1,n+1,dtype=float)
        self.u=(self.j+b)**2+D
        h=n+1+b
        assert D/h**2<.01
        self.tail=[]
        # y<=1e9 and n<=400000. All zeta arguments and powers are within
        # the normal floating-point range on the test domains.
        for m in range(1,10):
            c=0.
            for k in range(8):
                p=4*m+2*k
                c+=(-D)**k*math.comb(2*m+k-1,k)*(zeta(p-1,h)-b*zeta(p,h))
            self.tail.append(c*(-1)**(m+1)/m)
    def log(self,s):
        assert abs(s)<.05*self.u[-1]
        return np.sum(self.j*np.log1p((s/self.u)**2))+sum(c*s**(2*m) for m,c in enumerate(self.tail,1))
    def derivs(self,y):
        den=self.u**2+y*y
        d1=np.sum(self.j*2*y/den)
        d2=np.sum(self.j*2*(self.u**2-y*y)/(den**2))
        for m,c in enumerate(self.tail,1):
            d1+=c*(2*m)*y**(2*m-1)
            d2+=c*(2*m)*(2*m-1)*y**(2*m-2)
        return d1,d2
    def integral(self,y,h):
        # Return the Gaussian-normalized central contribution to inversion.
        e,s2=self.derivs(y)
        assert 0<=e<tau and s2>0
        sigma=s2**.5
        base=self.log(y)
        vs=np.arange(0.,12.+h*.1,h)
        ratio=[]
        for v in vs:
            x=v/sigma
            w=self.log(y+1j*x)-base-1j*x*e
            ratio.append(np.exp(w))
        i=np.trapezoid(np.real(ratio),vs)*(2/pi)**.5
        return i,max(abs(t) for t,v in zip(ratio,vs) if v>=10)
    def middle(self,k):
        x=(k+self.b+.5)**2+self.D
        return self.log(1j*x).real/math.sqrt(x)

def potential(s,D,b=bstar):
    # C10 real parts. Integral at 0 understood as the convergent improper integral.
    A=quad(lambda u:math.log(abs(1+(s/u)**2))/2,0,D,epsabs=1e-9)[0]
    E=quad(lambda t:(b-t)*math.log(abs(1+(s/(D+t*t))**2)),0,b,epsabs=1e-11)[0]
    B=(np.sqrt(D+1j*s)+np.sqrt(D-1j*s)-2*math.sqrt(D)).real
    return tau*s.real-A-pi*b*B+E

# C8. Compare direct sums of midpoint errors to the exact logarithmic oscillation.
def mid(a,h,n=8192):
    def F(v):
        t=v*np.log(np.hypot(v,h))-v
        if h:t+=h*math.atan(v/h)
        return t
    vals=np.arange(-n,n+1)-a
    return np.sum(np.log(np.hypot(vals,h)))-F(n+.5-a)+F(-n-.5-a)
for h in (0.,.02,.5,1.2):
    for a in (.1,.25,.5,.8):
        assert abs(mid(a,h)-math.log(abs(1-np.exp(-2*pi*h+2j*pi*a))))<1.1e-5

D=100
obj=Product(D,1200)
obj2=Product(D,1600)
for y,x in ((3.,0.),(4.,7.),(40.,850.),(200.,3300.),(500.,15000.)):
    s=y+1j*x
    # The (1/u^2) tail is handled by the reciprocal variable on the final interval.
    def integrand(t):
        q=(s/(D+(t+bstar)**2))**2
        return .5*t*math.log1p(2*q.real+abs(q)**2)
    top=10*math.sqrt(abs(s)+D)
    a1=quad(integrand,0,top,epsabs=1e-8,epsrel=1e-11,limit=200)[0]
    a2=quad(lambda v:integrand(1/v)/v**2,0,1/top,epsabs=1e-8)[0]
    assert abs(a1+a2-potential(s,D))<2e-6
    assert abs(obj.log(s)-obj2.log(s))<2e-8
    assert obj.log(s).real<=obj.log(y)+1e-9
for y in (0.,1.,100.,1000.,20000.):
    a,tail=obj.integral(y,.08)
    a2,tail2=obj2.integral(y,.04)
    assert abs(a-1)<.04 and abs(a-a2)<1e-8 and max(tail,tail2)<1e-10
    print('C6-10 saddle y=%g ratio %.8f'%(y,a))
for b in (.10,bstar,.40):
    hp=Product(4,190000,b)
    v=hp.middle(30000)
    assert abs(v-(math.log(2)-pi*b))<.003
    print('C8-9 midpoint growth b=%.8f sample %.6f target %.6f'%(b,v,math.log(2)-pi*b))
# C11: exactly one j-fold factor at each specified root.
assert np.all(np.diff(obj.u)>0)
for k in (1,2,3,10,40):
    assert abs(math.sqrt(obj.u[k-1]-D)-k-bstar)<1e-13
    others=np.delete(obj.u,k-1)
    assert np.min(abs(1-(obj.u[k-1]/others)**2))>0
    psi=lambda eps:abs(1-((obj.u[k-1]+eps)/obj.u[k-1])**2)
    assert abs(math.log(psi(.0002)/psi(.0001),2)*k-k)<1e-5

# C12: log of the leading saddle density. This sample does not certify
# positivity for D=12. It only checks the edge exponent algebra.
obj3=Product(12,240000)
y=1.e9
e,s2=obj3.derivs(y)
z=(tau-e)*(obj3.log(y)-y*e-.5*math.log(2*pi*s2))
assert abs(z+.5*math.log(2)**2)<.005
print('C12 saddle edge exponent %.7f, target %.7f'%(z,-.5*math.log(2)**2))
print('C1-C12 finite checks passed.')

def certificate():
    # Pure integer interval proof for the startup delay.
    # exp(p) comparisons in this certificate use no floating point operations.
    from fractions import Fraction
    def ataninv(q):
        terms=[Fraction((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(11)]
        return sum(terms[:-1]),sum(terms)
    a,b=ataninv(5)
    c,d=ataninv(239)
    pi0,pi1=16*a-4*d,16*b-4*c
    # Machin identity and ln 2 = 2 atanh(1/3).
    l0=sum(Fraction(2,(2*j+1)*3**(2*j+1)) for j in range(14))
    l1=l0+Fraction(9,4*29*3**29)
    assert Fraction(2206356,10**7)<l0/pi1 and l1/pi0<Fraction(2206357,10**7)
    assert Fraction(2206356,10**7)**2-Fraction(1,6)>Fraction(-12,100)
    unit=10**14
    scale=10**100
    bs=(2206356,2206357)
    def split(c,d):
        return c//d,-(-c//d)
    def power(c,d,j):
        # c/d is a signed rational. Use an outward-rounded interval.
        neg=c<0 and j%2
        l,h=split(scale*abs(c),d)
        a=b=scale
        while j:
            if j%2:
                a,b=(a*l)//scale,-(-b*h//scale)
            if j>1:l,h=(l*l)//scale,-(-h*h//scale)
            j//=2
        return (-b,-a) if neg else (a,b)
    def times(a,b,c,d):
        return min(a*c,a*d,b*c,b*d)//scale,-(-max(a*c,a*d,b*c,b*d)//scale)
    def part(a,b,k,lo,hi):
        # D in [lo,hi]/10^14
        l=h=scale
        xx=(11*k*(unit//4))**2
        for j in range(a,b+1):
            u=((j*10**7+bs[0])**2+lo)**2
            v=((j*10**7+bs[1])**2+hi)**2
            i,jj=power(u-xx,u,j)
            m,n=power(v-xx,v,j)
            if u<=xx<=v:
                i=min(i,0)
                n=max(n,0)
            l,h=times(l,h,min(i,m),max(jj,n))
        return (l,h)
    J=384
    bound=32
    left=-12*unit//100
    right=60*unit//100
    w=[5,5,4,2,0,-2,-4,-5,-5,-5,-4,-2,0,2,4,5]*3
    r=[sum(a*b for a,b in zip(w,w[k:])) for k in range(len(w))]
    factors=[]
    for k in range(1,len(w)):
        # j>J has 1 <= u_j/j^2 <= (1+1/j)^2.
        # lower product via 1 - sum j*x^2/u_j^2,
        # upper product via reciprocal of 1 + the same sum.
        xx=(11*k)**2
        l=scale-scale*xx//(32*J*J)-1
        a=xx*(J+1)**2
        b=32*(J+2)**4
        h=scale*b//(a+b)+1
        factors.append(times(l,h,*part(bound+1,J,k,left,right)))
    def bound_on(a,b):
        s=r[0]*scale
        for k,t in enumerate(factors,1):
            lo,hi=times(*t,*part(1,bound,k,a,b))
            s+=2*max(lo*r[k],hi*r[k])
        return s
    q=[(left,right)]
    worst=-10**1000
    n=0
    while q:
        a,b=q.pop()
        x=bound_on(a,b)
        if 50*x < -scale*r[0]:
            worst=max(x,worst)
            n+=1
        else:
            assert b-a>unit//100000,(a,b,x/scale)
            m=(a+b)//2
            q.extend([(a,m),(m,b)])
    assert n==5 and 50*worst < -scale*r[0]
    print("C13 interval certificate:",n,"cells, maximal upper bound",worst/(scale*r[0]))
certificate()
