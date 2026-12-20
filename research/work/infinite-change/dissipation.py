"""Algebra checks for the non-equilibrium bound. Deterministic verification, no inference from sample paths."""
import numpy as np
from scipy.integrate import quad
from math import log,sqrt
def test():
    rng=np.random.default_rng(27111)
    for size in range(2,10):
        for _ in range(100):
            p=rng.dirichlet(np.ones(size))
            r=rng.uniform(-1,1,size)
            q=r*p;u=rng.normal(size=size)
            k=rng.uniform(.01,2,(size,size));np.fill_diagonal(k,0)
            Q=k.T-np.diag(k.sum(axis=1))
            dp=Q@p;dq=Q@q+u
            mat=lambda a,b:np.outer(a,b)-np.outer(b,a)
            w=mat(p,q);dw=mat(dp,q)+mat(p,dq)
            deriv=.5*np.sum(dw*np.sign(w))
            assert deriv<=sum(abs(u))-.5*np.sum((k+k.T)*abs(w))+2e-12
            a=k*p[:,None]
            m=np.minimum(a,a.T)*(p[:,None]+p[None,:])*abs(r[:,None]-r[None,:])
            assert np.all((k+k.T)*abs(w)>=m-1e-13)
    print('800 derivative and edge inequalities checked')
    integrand=lambda d:log((1+d)/(1-d))/d if d else 2.
    entropy=quad(integrand,0,.5,epsabs=1e-13)[0]
    # series for the integrated binary asymmetry
    e2=2*sum(.5**(2*j+1)/(2*j+1)**2 for j in range(60))
    assert abs(entropy-e2)<2e-14 and entropy<=2
    print('Dissipation of the weakening ring',entropy)
    for n in [1,4,9,37,100,250,1024]:
        # exact event-count propagation for a ring with a fixed directional preference
        for d in [0,.01,.2,.5,.91]:
            mass=np.array([1.])
            for j in range(n):mass=np.convolve(mass,[(1-d)/2,(1+d)/2])
            mean=mass@np.abs(2*np.arange(n+1)-n)
            # Same score argument for termination at the n-th event, integrating stopped exposure
            cost=n*d*log((1+d)/(1-d))
            assert mean<=sqrt(n)+(sqrt(n)+1)*1.5+sqrt(n*cost)+1e-12
            assert abs(mass.sum()-1)<2e-13
    n=10000
    lower=max(0,.95*.8*sqrt(n)-1-1.5*(1+1/sqrt(n)))**2
    print('10000 steps, <=10% errors, >=95% joint probability; entropy at least',lower)
    assert 5400<lower<5401
if __name__=='__main__':test()
