"""Rational enclosures for D1--D9 and the two-module 100-step counterexample."""
from fractions import Fraction as F
from math import factorial
import numpy as np
from scipy.linalg import expm

def down(x):
    return F(x*10**25//1,10**25)
def up(x):
    return -down(-x)
def pos(x):
    assert 0<=x<6
    z=sum(x**j/factorial(j) for j in range(51))
    return z,z+x**51/factorial(51)/(1-x/52)
def decay(x):
    return down(1/pos(up(x))[1]),up(1/pos(down(x))[0])
def logs(x):
    z=(x-1)/(x+1)
    h=sum(2*z**(2*j+1)/(2*j+1) for j in range(30))
    return h+2*abs(z)**61/(61*(1-z*z))
def calc(l,d,t):
    # bounds first for E(r)=exp(-rt), then for G(r)=integral E(r)
    assert 0<l<d
    a,b=decay(l*t);u,v=decay(d*t)
    w=l/(d-l)
    x=(1-b)/l;y=(1-a)/l;z=(1-v)/d;g=(1-u)/d
    return ((a+w*(a-v)+u)/2,(b+w*(b-u)+v)/2,
            x+w*(x-g),y+w*(y-z),z,g)
t=F("2.68")
a,b=F("1.28"),F(".55")
la,lb=logs(a),logs(b)
assert a*la+b*lb<0
_,ss,x,y,z,g=calc(a,a+b,t)
assert ss<F(".0491")
assert a*(x-g)+b*z-a*y*la-b*z*lb>F(".98")
print("D3 limit: failure upper",float(ss),"first-report scaled margin >",float(a*(x-g)+b*z-a*y*la-b*z*lb))

n=100
om=F("2.743")/10**326
e=F(1,10**100)
ya,yb=F(".00051954221244914"),F(".0005151281833652")
def v(y):return y**(n-1)*(1-y)/2/(1-y**n)
def ell(y):return (y-y**n)/(1-y**n)
a,b=v(ya)/(1-v(ya))/om,(1-6*e)*v(yb)/om
pa,pb=(1+ya)**(-99),(1+yb)**(-99)
assert 0<a<3 and 0<b<3 and a*om<e and (a*pa+b*pb)/(a+b)>F(".950003")
assert n*om+e+om/e<10*e
l=a*(1-ell(ya));d=a+b*(1-ell(yb))
l0,l1=down(l),up(l);d0,d1=down(d),up(d)
# U_A is the survival of Exp(l)+Exp(d) and U_B that of Exp(d).
# Both decrease with either rate. Exact monotone interval bounds follow.
_,sh,_,_,_,_=calc(l0,d0,t)
sl,_,ia,_,ib,_=calc(l1,d1,t)
rho=(down(a)*down(pa)*ia+down(b)*down(pb)*ib)/2-F(1,10**90)
assert (1-sh)-F(1,10**90)>F(".95091")
assert rho/(1-sl+F(1,10**90))>F(".95025")
assert t/om<9771*10**322
assert (1+F(".00051824832900875"))**99>F(20,19)
assert F(".00051824832900875")**99/2<om
assert (1-om)*decay(F(1091*10**323)*om/(1-om))[0]>F(".05")
print("100 steps: Palm, deadline, first conditional",float((a*pa+b*pb)/(a+b)),
      float(1-sh),float(rho/(1-sl+F(1,10**90))))
def exact_test(n,ya,yb):
    # Independent CTMC, product with run length (cap n) for direct forward law.
    va,vb=[1/(2*sum(y**(-j) for j in range(n))) for y in [ya,yb]]
    e=.04
    ca,cb=va/(2-2*va),(.5-3*e)*vb
    size=2*n+2
    C=np.zeros((size,size))
    for s,y,c in [(0,ya,ca),(n+1,yb,cb)]:
        for j in range(n):C[s+j+1,s+j]=c*y**(-j)
    F=C+C.T
    pi=F.sum(axis=1);pi[0]=e;pi[-1]+=2*e
    F[0,-1]=F[-1,0]=e/2
    R=F/pi[:,None]
    assert np.allclose(pi.sum(),1) and max(R.sum(axis=1))<=1+1e-12
    Q=R-np.diag(R.sum(axis=1));H=Q.copy()
    H[0,1]=H[n+1,n+2]=0
    for t in [.1,2.,7.]:
        S=pi@expm(t*H)@np.ones(size)
        K=np.zeros(((n+1)*size+1,)*2)
        for i in range(size):
            for j in range(size):
                for k in range(n+1):
                    if i==j:kk=k
                    elif C[i,j]:kk=min(n,k+1)
                    elif C[j,i]:kk=0
                    else:kk=k
                    if i!=j and C[i,j] and j in [0,n+1]:
                        if kk==n:K[k*size+i,-1]+=Q[i,j]
                    else:K[k*size+i,kk*size+j]+=Q[i,j]
        Kd=expm(t*K)
        truth=pi@Kd[:size,-1];surv=pi@Kd[:size,:-1].sum(axis=1)
        assert abs(surv-S)<1e-10
        # convolution in D4 via differential equations V_0'=H V_0;
        # V_j' = V_(j-1) - V_j, last row integrates the observation.
        J=np.zeros((size+2*(n-1)+1,)*2);J[:size,:size]=H
        for i,r,c,y in [(0,n,ca,ya),(1,2*n+1,cb,yb)]:
            for k in range(n-1):
                j=size+2*k+i;J[j,j]=-1;J[j,r]=1;r=j
            J[-1,r]=c*(1+y)**(1-n)
        assert abs(expm(t*J)[-1,:size].sum()-truth)<1e-10
for n in range(3,9):exact_test(n,.31,.27)
print("D4: 18 full forward/conditional backward law comparisons passed.")
