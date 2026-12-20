"""Independent checks of age encodings and Fourier gears."""
from itertools import product
from math import pi,log,ceil,sqrt
import numpy as np
from scipy.special import xlogy
from scipy.stats import binom
def H(x):return -sum(xlogy(x,x))
for g,k,depth in [(5,2,7),(3,3,4),(2,5,3)]:
    for arithmetic in [False,True]:
        c=[i*g if arithmetic else sum(g**j for j in range(1,i+1)) for i in range(k)]
        B=c[-1]+1
        t=np.array([1+sum(c[x]*B**(depth-1-i) for i,x in enumerate(row)) for row in product(range(k),repeat=depth)])
        assert t[0]==1 and t[-1]==B**depth and (np.diff(t)>0).all()
        for j in range(depth):
            groups=t.reshape(k**j,k,-1)
            y=groups-groups[:,:1,:1]+1
            if not arithmetic:
                assert (y[:,1:,0]>g*y[:,:-1,-1]).all()
            else:
                u=B**(depth-1-j)
                for idx in range(k):
                    assert np.max(y[:,idx,:]-c[idx]*u)<=u
                    if idx+1<k: assert np.min(y[:,idx+1,:]-c[idx]*u)>g*u
        w=np.linspace(.1,2.,24)**1.1;w/=w.sum()
        state=np.exp(-1j*t[:,None]*np.linspace(.61,.64,24)[None,:])*np.sqrt(w)
        def entropy(block):
            p=np.linalg.eigvalsh(block.conj().T@block/len(block)).clip(0)
            return H(p)
        av=[np.mean([entropy(x) for x in np.split(state,k**j)]) for j in range(depth+1)]
        assert av[0]<=H(w)+1e-9 and abs(av[-1])<1e-8 and max(np.diff(av))<1e-8
        for x in [0,.5,1.]:
            times=t*x/t[-1]
            e=np.linspace(0,3,24)
            psi=np.exp(-1j*times[:,None]*e)*np.sqrt(w)
            approx=np.exp(-1j*times[:,None]*np.round(e,1))*np.sqrt(w)
            assert np.max(np.linalg.norm(psi-approx,axis=1))<=.05+1e-12
print("Q2–Q5 prefix and entropy checks passed")
for d in [7,17,31,64,128,257]:
    for u in np.linspace(.01,d*.5,120):
        p=abs(np.fft.ifft(np.exp(-2j*pi*np.arange(d)*u/d)))**2
        dist=abs((np.arange(d)-u+d/2)%d-d/2)
        assert 1-p[0]<=(2*pi*u)**2+1e-10
        assert abs(p.sum()-1)<1e-11
        for z in [2.,3.,5.,10.,20.]:
            assert p[dist>z].sum()<=.5/(z-1)+1e-10
# Test a finite version of D2 via the exact zero-read probabilities of coarser gears.
K=64;d=8192;v=.58;W=22;a=2;B=d**(1/v);R=1e7
theory=(log(d/(2*W))/log(B)-1/K)*(1-.5/((1-1/a)*W-1)-pi*pi*d*d/(B*B-1))
for t in np.geomspace(1,R,18):
    total=0.
    for theta in np.arange(K)/K:
        u=t*d/B**(np.arange(int(log(R*d)/log(B))+1)+theta)
        good=np.flatnonzero((W<=u)&(u<=d/2))
        if good.size:
            i=good[0]
            p=abs(np.fft.ifft(np.exp(-2j*pi*np.arange(d)*u[i]/d)))**2
            idx=np.arange(d)
            exact=p[(idx>=u[i]/a)&(idx<=a*u[i])].sum()
            zero=np.prod((np.sinc(u[i+1:])/np.sinc(u[i+1:]/d))**2)
            total+=exact*zero/K
    assert total>=theory
# Check the compressed repeated Fourier experiment for exact equality.
d=7;n=3
indices=np.arange(d**n)
digits=np.array(list(product(range(d),repeat=n)))
weight=digits.sum(axis=1)
U=np.zeros((d**n,n*(d-1)+1))
U[indices,weight]=1/np.sqrt(np.bincount(weight)[weight])
assert np.linalg.norm(U.T@U-np.eye(U.shape[1]))<1e-10
F=np.exp(2j*pi*digits@digits.T/d)/d**(n/2)
for t in [.7,1.5,2.66]:
    x=np.exp(-2j*pi*t*weight/d)/d**(n/2)
    assert np.linalg.norm(F@x-(F@U)@(U.T@x))<1e-9
for e in [.1,.05,.01,.00001]:
    n=2*ceil(4*log(1/e))+1
    assert binom.cdf(n//2,n,.75)<e
print("D1–D4 Fourier probabilities, mixed origins and median compression checked.")
