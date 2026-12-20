"""Exact signs in SC30, position reconstruction, and finite table checks."""
from fractions import Fraction as F
from math import factorial,log
import numpy as np
from scipy.optimize import brentq
from schedule_test import peak,peak_w,seconds,yr,x_off,LO,HI,a
def certified():
    root=F(19,100)
    assert sum(F(3322,1000)**n/factorial(n) for n in range(21))>1/root**2
    assert 1-2*root**2/(1-root**2)-4/F(4322,1000)<0
    x0=F(815,1000)
    h=(F(5,4)-x0)/256
    base=10**15
    def lower(n):
        v=x0+n*h
        if n==256: return 0
        exponent=x0-F(5,4)+1-1/(1-16*(v-1)**2)
        assert exponent<0
        r=int(base*max(F(0),1+exponent/65536))
        for _ in range(16):r=r*r//base
        return r
    yl=h*sum(min(lower(i),lower(i+1)) for i in range(256))/base
    assert yl>F(1907,10000)
    print('SC30 rational lower sum =',yl,'=',round(float(yl),11))
def z_age(w):
    if w<=0: return 0.
    if w<.017: return float(np.exp(.5-.25/w))
    return brentq(lambda z:seconds(x_off(z))+w,1e-10,.99999999999,xtol=1.e-14)
alpha=-seconds(x_off(peak))
def law():
    print('M %.11f, alpha %.11f'%(peak,alpha))
    # The two independent positions determine the quantile in the active branch.
    us=np.linspace(.0001,peak-.0001,500)
    tx=np.array([seconds(x_off(x)) for x in us])
    ty=np.array([seconds(brentq(lambda w:yr(w)[0]-x,peak_w,HI)) for x in us])
    assert np.all(tx>ty) and np.all(np.diff(tx-ty)<0)
    u=np.linspace(peak,.999999,5000)
    assert np.all(np.diff(u*(1-u*u)*(1-2*np.log(u))**2)<0)
    for gap in (.02,.1,.25,.5,1,2,3):
        d=z_age(gap+alpha)
        print('Delta %.2f: global D %.8f, success %.8f'%(gap,d,(1+d)/2))
        assert peak<d<1
    # SC21. Separation between consecutive dates chosen to make d=3/4.
    h=-seconds(x_off(.75))
    for n in (3,6,10):
        vals=np.array([0.]+[z_age(h*i) for i in range(1,n+1)])
        i,j=np.indices((n,n))
        H=vals[np.maximum(j-i+1,0)]
        D=np.diff(H,axis=1,prepend=np.zeros((n,1)))
        assert abs(np.linalg.det(H)-.75**n)<2e-12
        assert np.linalg.norm(np.linalg.inv(D),np.inf)<=2
    print('SC20-22 finite ranks and inverse bounds passed')
if __name__=='__main__':
    certified()
    law()
