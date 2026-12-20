"""Check the N and M comparisons on independent deterministic examples."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigvalsh
from scipy.special import expit

def ratio_int(g,k,u,L):
    # log(1+v) change of variables, r=z'/z = exp(u), z=exp(L)
    def kernel(t):
        a=-math.expm1(-g*math.log1p(math.expm1(u)*math.exp(-t)))
        if a==0:return 0.
        v=math.exp((1-k*g)*(t+L))*a**k
        if k==2 and g==.5:
            return v/np.logaddexp(1.,g*(t+L)-math.log(a))
        return v
    return quad(kernel,0,max(55,u+52),points=[u],epsabs=1.e-11,epsrel=1.e-11)[0]

for k,g in [(2,.4),(3,.4),(3,1/3)]:
    ref=ratio_int(g,k,math.log(2),0)
    for l in [3,9,24,48]:
        y=ratio_int(g,k,math.log(2),l)
        assert abs(y/ref/math.exp((1-k*g)*l)-1)<1.e-10
print('Scaled integrals for r=2 verified, including both critical powers.')
for L in (10.,30.,100.,300.):
    v=ratio_int(.5,2,math.log(2),L)
    w=ratio_int(.5,2,L,L)
    print('ln z %.0f JE(2z)=%.9g JE(z squared)=%.9g'%(L,v,w))
    if L>10:
        assert v<v0 and w>w0 and w<2*math.log(2)
    v0,w0=v,w
assert abs(w-2*math.log(2))<.05
# Stress disjoint cells with isolated steep drops. Only the packing
# argument is discretized here. No derivatives are estimated numerically.
rng=np.random.default_rng(68084)
tests=0
for step in (1e-5, .02,1.,50.):
    x=np.arange(0,32768.)
    for shift in [1.,15.,600.,6000.]:
        a=np.array([20.,200.,700.,800.,10000.,22000.])
        h=lambda y:np.sum(expit((a[:,None]-y[None,:])/step)*.004,axis=0)
        d=h(x)-h(x+shift)
        assert min(d)>=0
        for p in (0,1):
            w=d.copy()
            if p:w[d>0]=1/np.logaddexp(1.,-np.log(d[d>0]))
            for mass in [.15,1.,2.,5.]:
                e=np.cumsum(w)
                groups=[];u=0.
                while u+mass<e[-1]:
                    start,end=np.searchsorted(e,[u,u+mass],side='right')
                    v=d[start:end+1]
                    groups.append((float(min(v)),float(max(v))))
                    u+=mass
                # A boundary cell can be shared. Adjacent intervals have
                # disjoint interiors, so their oscillations still sum to <= TV.
                bad=sum(b*b for a,b in groups if a<b/2)
                assert bad<=4*(np.abs(np.diff(d)).sum())**2+1.e-12
                kept=sum(b*b for a,b in groups if a>=b/2)
                assert np.dot(w,d*d)<=mass*(kept+bad+max(d)**2)+1.e-10
                tests+=1
print(tests,'window partitions, including steep monotone stairs, passed.')
# M2: normalizing the two blocks independently. Relative entropy against
# the product depends on the singular values of the cross block.
for n in (1,5,22,48):
    x=np.sort(rng.uniform(0,5,n))
    y=np.sort(rng.uniform(0,5,n))
    for gap in (3.,5.,7.):
        dx=(x[:,None]+y[None,:]+gap)/2
        c=1./(4*np.sinh(dx)**2*n)
        m=np.block([[np.eye(n),c],[c.T,np.eye(n)]])
        d1=-.5*np.linalg.slogdet(m)[1]
        d2=-.5*np.log1p(-eigvalsh(c@c.T)).sum()
        assert abs(d1-d2)<2e-14
        assert d1<=2*math.exp(-2*gap)
print('Cross-block entropy by two methods passed, 12 finite matrices.')
