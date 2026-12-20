"""Integer certificate H1, exact coefficients H3-H5, continuous checks."""
from fractions import Fraction as F
from math import log, log2, exp, asinh, sqrt, hypot
p=F(19,20)
lo=F(int(float(p)**(1/9)*10**12),10**12)
hi=lo+F(1,10**12)
assert lo**9<p<hi**9
assert 2**(8*58)<p**64/(1-lo)**63<p**64/(1-hi)**63<2**(8*59)
assert (p**64/(1-lo)**63)**100>2**(8*5814)
print('root interval',lo,hi,'bit lower',8*log2(float(p))-63/8*log2(1-float(lo)))
v=F(2);eta=F(1,20)
assert (v-1)/2+(v*v-1)/(4*v*eta)==8
assert (v+1)/2-(v*v-1)/(4*v*(1+eta))==F(8,7)
def ell(x,y):return x*log(x/y)-x+y
n=0
for i in range(-82,83):
    u=exp(i/10);w=1/u
    for j in range(-65,66):
        r=j/10
        f=u*exp(-r);g=w*exp(r)
        a=ell(u,f)+ell(w,g);b=ell(w,f)+ell(u,g)
        sigma=(u-w)*log(u/w)
        assert b<=(sqrt(max(0,a))+sqrt(sigma))**2+1e-8
        for v in [1.0,1.9,2.,3.4,5.]:
            up=exp(asinh((w-u)/(2*v)));wp=1/up
            cost=v*(ell(up,f)+ell(wp,g))
            bound=(v-1)*a/2+(v+1)*b/2-(v*v-1)/(4*v)*sigma
            assert cost<=bound+1e-7
            if v==2:assert cost<=8*a+8*b/7+1e-7
            n+=1
print(n,'two-way transformations passed')
for j in range(9):
    s=1<<j
    assert 1<=s<2*s<4*s<=1024
    assert s>1 or 4*s<1024
ll=F(1,20)+F(1,800)+F(1,3*20**3)/(1-F(1,20))
assert ll<F(513,10000)
assert F(7,8)*(64*p/(7*F(513,10000)))**8>2**59
print('H6 exact lower exceeds 59 bits, nominal bound',log2(7/8)+8*log2(64*float(p)/(-7*log(float(p)))))
import random
rng=random.Random(721)
for _ in range(5000):
    f,g=[exp(rng.uniform(-10,10)) for _ in range(2)]
    b,c,d,e=[rng.uniform(.00001,1.) for _ in range(4)]
    measured=ell(g*c,f*d)+ell(f*b,g*e)
    pred=b*ell(f,g)+c*ell(g,f)+g*ell(c,d)+f*ell(b,e)+(f-g)*(d-c+b-e)
    assert abs(pred-measured)<=1e-9*(1+measured)
print('Y2: 5000 flow identities checked')
# H6. No floating-point assumptions for the first-year entropy improvement.
def mirror_log_bracket(t, n=48):
    # ln(t)=2 atanh((t-1)/(t+1)) for rational t>=1.
    assert t>=1
    z=(t-1)/(t+1)
    s=sum(2*z**(2*j+1)/(2*j+1) for j in range(n))
    return s,s+2*z**(2*n+1)/((2*n+1)*(1-z*z))
assert F(1,19)<(F(2,5)*p)**3
assert (p**2)**3*19**2>4**3
assert mirror_log_bracket(F(5,2))[0]>F(91,100)
assert mirror_log_bracket(F(12))[0]>F(248,100)
hstar=F(348,100)-12/(19*p*p)-3/(p*p)*(F(1,4)+F(257,100)*p/12)**2
assert hstar>F(20966,10000)>3*mirror_log_bracket(F(2))[1]
assert 8*F(7,8)*(64*p/(7*F(513,10000)))**8>2**62
print("H7 exact certificate, first-year entropy lower",hstar,"d strictly exceeds 2^62")
# H7. Lower A, upper B and exact C by rational arithmetic.
l7,c7,t7,x7,m7=map(F,('0.0513','0.329','0.034','0.14','0.014'))
s7=F(2,5)
assert c7<s7-s7**2/2+s7**3/6-s7**4/24
assert l7>c7*(1-p) and x7>p*t7
k7=8*c7/(l7-c7*m7)
A7=1+mirror_log_bracket(1/t7,170)[0]+8*mirror_log_bracket(l7/(l7-c7*m7))[0]-k7*m7-F(7,8)*mirror_log_bracket(F(5,3))[1]
B7=mirror_log_bracket(x7/(p*t7))[1]/p+1/(4*k7*p**5*t7**2)
C7=1/(p*p*t7)-1/(p*x7)
assert A7>F('3.897') and 0<B7<F('6.503') and C7>F('25.07')
assert F('3.897')-F('6.503')**2/(4*F('25.07'))>F('3.475')>5*mirror_log_bracket(F(2))[1]
assert 32*F(7,8)*(64*p/(7*l7))**8>2**64
print("H8 exact certificate, extra nats above",float(A7-B7**2/(4*C7)),"d strictly exceeds 2^64")
