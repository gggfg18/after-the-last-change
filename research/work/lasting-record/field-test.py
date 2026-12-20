"""Independent physical-field integration and exact rational margin checks."""
from fractions import Fraction as Q
from itertools import product
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from math import sin
h=Q(1,100);delta=Q(1,10**8)
lo,hi=Q(1414,1000),Q(1415,1000)
assert lo**2<2<hi**2
B=Q(1045,1000)
assert 1/(1-3*hi*h)<B and 2+6*B**4<10
assert (5+Q(8,3))/20<Q(2,5)
assert (1-14*hi*h/6-Q(136,10)*h*h)/2>Q(48,100)
assert Q(2,5)*(128+2+3+243)+92*Q(8,9)<233
assert (22*lo/6-233*h)/2>Q(142,100)
assert 8*h*delta<Q(48,100)*h**3 and 96*h*h*delta<Q(142,100)*h**5
print('G4 rational estimates OK')
times=np.arange(1,4)*float(h)
def calc(sign,mu):
    # Keep physical field as well as normalized mode. No rescaling in the physical equation.
    def rhs(t,z):
        a,x,v,y,d,chi=z
        f=sign*np.sqrt(1+a**4)
        return [f,v,-2*f/a*v-(mu+2)*a*a*x,d,-mu*a*a*y,a*a/(1+a**4)]
    a,x,v,y,d,chi=solve_ivp(rhs,(0,.031),[1,0,1,0,1,0],t_eval=times,rtol=1e-13,atol=1e-15,method='DOP853').y
    assert max(abs(x*a-y))<1e-13
    F=a/(1+a**4)
    return x/F*(a*F),chi
for sign in [1,-1]:
    y0,co=calc(sign,0)
    assert max(abs(y0-times))<1e-13
    print('G1',sign,'chi',co)
    for mu in np.r_[np.linspace(-2,-.5,31),np.linspace(.5,2,31)]:
        vals,c=calc(sign,mu)
        for err in product([-1e-8,1e-8],repeat=3):
            x,y,z=vals*(1+np.array(err))
            assert sign*(2*x-y)*(y*y-x*x-x*z)>0
    def discrepancy(mu):
        val,_=calc(sign,mu)
        return val[1]/val[0]-sin(.02)/sin(.01)
    m=brentq(discrepancy,.5,2,xtol=1e-14)
    val,_=calc(sign,m)
    assert abs(discrepancy(m))<3e-14
    print('G3 fitted mu %.11f, normalized samples'%m,*['%.12f'%v for v in val/val[0]])
    x,y,z=calc(sign,1)[0]
    print('mu=1',sign,'C',2*x-y,'Delta',y*y-x*x-x*z)
print('G1-G4 OK. The proof of uniform tolerances does not depend on the sample grid.')
