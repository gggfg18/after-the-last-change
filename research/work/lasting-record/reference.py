"""Finite independent checks of E2, E3 and the two oracle estimates in E4-E6."""
import math
from scipy.stats import poisson,binom
from scipy.integrate import quad
import numpy as np
from numpy.polynomial.legendre import leggauss

def check_phase(c,alpha,rho,y):
    u=math.log(y)/rho; mu=c/alpha*math.expm1(alpha*u)
    a,b=map(int,poisson.ppf([1e-13,1-1e-13],mu))
    k=np.arange(a,b+1)
    V=1+k*alpha/c
    Z=V**(rho/alpha)
    f=np.sin(2*np.pi*Z)*np.sqrt((1+u)/(1+np.log(V)/alpha))
    wt=poisson.pmf(k,mu); wt/=sum(wt)
    first=wt@f
    if alpha==2*rho:
        target=np.exp(-np.pi**2*alpha/(2*c))*np.sin(2*np.pi*y)
        assert abs(first-target)<0.001
    return first
for c,rho in [(1,.5),(4,.5),(.5,.12),(3,.25)]:
    y=720.25
    print('E2 c rho mean limit',c,rho,check_phase(c,2*rho,rho,y),np.exp(-np.pi**2*rho/c))
assert check_phase(10,1.5,.5,120.25)>.99

def oracle(Y,L,M,beta):
    # One signal and M ticks inside a box: compare the exact rank law with the
    # upper bound from integration by parts. Here beta = alpha/rho.
    x,w=leggauss(256)
    Z=Y*(1+1/L)
    y=(Y+Z)/2+x*(Z-Y)/2
    w=w*(Z-Y)/2
    t=np.log(y/Y)/math.log(Z/Y) if beta==0 else ((y/Y)**beta-1)/((Z/Y)**beta-1)
    weights=w/(y*math.log(Z/Y))
    m=binom.pmf(np.arange(M+1)[:,None],M,t)
    den=m@weights
    bias=m@(weights*.25*np.sin(2*np.pi*y)/np.sqrt(1+2*np.log(y)))
    assert abs(den.sum()-1)<1e-10
    top=.25/(Y*math.log(Z/Y)*math.sqrt(1+2*math.log(Y)))
    assert np.abs(bias).sum()<=top*(2+math.pi*math.sqrt(M))/(2*math.pi)+1e-11
    assert max(abs(bias/den))<=.25
for Y in (8.,16.,32.):
    for L in (1,2,4,10):
        for beta in (-2,0,.5,1.5):
            for M in (0,1,4,12,60):oracle(Y,L,M,beta)
print('E3: 240 ordered tick-rank distributions and integration bounds pass.')
for j in range(1,16):
    y=2**j
    bound=(1/3)/(2*y*(.5+np.log(2*y)))
    for k in [y,2*y-1]:
        a,b=k+1/12,k+5/12
        mass=math.log((1+2*math.log(b))/(1+2*math.log(a)))
        comp=quad(lambda x: 2/(x*(1+2*math.log(x))),a,b)[0]
        assert 0<bound<=mass+2e-15 and abs(comp-mass)<1e-14
        assert min(np.sin(2*np.pi*np.linspace(a,b,33)))>=.5-2e-10
print('E6: 30 one-bit phase gates checked at both ends of each dyadic band.')
