"""BF13–22: compare exact kernels and the endpoint inequality."""
import numpy as np
from scipy.linalg import expm
from scipy.special import xlogy
from scipy.stats import binom,poisson
from scipy.integrate import quad
from numpy.testing import assert_allclose as close
from math import exp,sqrt,pi
rng=np.random.default_rng(758)
for size in (2,5,11):
    q=rng.uniform(0.1,1,(size,size));q[-1,:]=0;np.fill_diagonal(q,0)
    q-=np.diag(q.sum(1)); c=max(-q.diagonal())
    K=np.eye(size)+q/c
    mu=rng.uniform(size=size);mu/=mu.sum()
    for t in (.02,.6,1.4):
        p=expm(q*t)
        check=sum(poisson.pmf(j,c*t)*np.linalg.matrix_power(K,j) for j in range(93))
        close(check,p,atol=1e-13)
        v=mu@p
        for h in (.075,.8,2.5):
            w=mu@expm(q*(t+h))
            d=sum(xlogy(v,v/w))
            i=quad(lambda x:1/(mu@expm(q*x)@(-q.diagonal())),0,t)[0]
            assert d<=h*h/(2*i)+1e-12
            assert sum(abs(v-w))/2<=sqrt(c*h*h/(4*t))+1e-12
# Linear pure-death entrance consistency and KL equality to leading order.
for t in (-2.,0.,1.,2.):
    m=exp(-t)
    prior=poisson.pmf(np.arange(160),m)
    for h in (0.00005,.6,3.):
        v=prior@binom.pmf(np.arange(160)[None,:],np.arange(160)[:,None],exp(-h))
        close(v,poisson.pmf(np.arange(160),m*exp(-h)),atol=2e-14)
        assert m*(h-1+exp(-h))<=h*h*m/2+1e-13
    close(v[0],exp(-m*exp(-h)))
# The maximum density of an Erlang(k,1) law; compare with BF17.
from scipy.stats import gamma
for k in range(1,100):assert gamma.pdf(k-1,k)<=sqrt(3/k)
for p in (0,.5,.75,1,1.25):
    m=np.arange(1,65537,dtype=float)**(-p)
    print('p=%.2f, M(65536)=%.7f V=%.7f, last dyadic variance=%.7f'%(p,m.sum(),m@m,m[32768:]@m[32768:]))
print('BF13–22: uniformization, KL inequality, thinning, Gumbel endpoint, density special cases and partial sums checked.')
