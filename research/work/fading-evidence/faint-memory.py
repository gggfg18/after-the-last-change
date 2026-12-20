"""Finite verification of grouped encoding and supporting inequalities."""
from itertools import product
import numpy as np
rng=np.random.default_rng(190051)
def support(a,m):
    a=np.sort(np.abs(a))[::-1]
    for k in range(m):
        tail=np.linalg.norm(a[k:])
        if tail<1e-14 or tail>=a[k]*np.sqrt(m-k)-1e-14:
            return sum(a[:k])+np.sqrt(m-k)*tail
    return sum(a[:m])
for n in range(1,13):
    for m in range(1,n+1):
        for _ in range(7):
            a=rng.normal(size=n)*np.exp(rng.uniform(-5,5,n))
            h=support(a,m)
            s=np.sort(abs(a))[::-1]
            assert max(sum(s[:m]),np.sqrt(m)*np.linalg.norm(s[m:]))<h+1e-10
            assert h<=sum(s[:m])+np.sqrt(m)*np.linalg.norm(s[m:])+1e-10
            v=rng.random(n)
            v*=min(1,np.sqrt(m)/np.linalg.norm(v))
            assert abs(v@a)<=h+1.e-11
            w=np.zeros(max(1,m-1))
            bins=[]
            for i,x in enumerate(v):
                j=np.argmin(w)
                bins.append(j)
                w[j]+=x*x
            assert w.max()<=3+1.e-12
            for j in range(len(w)):
                u=v[np.array(bins)==j]
                if not len(u):continue
                signs=np.asarray(list(product([-1,1],repeat=len(u))))
                r=(np.sin(signs@(u/2))@signs)/len(signs)
                rr=np.tan(u/2)*np.prod(np.cos(u/2))
                assert min(r-u/4)>-1.e-12 and np.max(abs(rr-r))<1e-11
print('546 support and grouped coding trials OK')
for n in range(2,9):
    xs=np.array(list(product([-1,1],repeat=n)))
    for d in (2,3,6,10,17):
        v=rng.normal(size=(n,d,d))+1j*rng.normal(size=(n,d,d))
        Q=np.linalg.qr(v)[0]
        a=rng.normal(size=n)
        mats=(Q*rng.choice([-1,1],size=(n,1,d)))@Q.transpose(0,2,1).conj()
        G=np.einsum('ni,i,ijk->njk',xs,a,mats)
        h=np.sort(rng.uniform(0,13,d));h[0]=0
        energy=.2+4*rng.random()
        Gp=G-.6*np.diag(h)
        psi=np.linalg.eigh(Gp)[1][:,:,-1]
        cost=np.mean(abs(psi)**2,axis=0)@h
        energy=max(energy,cost)
        b=np.mean(np.einsum('ni,nij,nj->n',psi.conj(),G,psi)).real
        S=max((min(1.,energy/h[2**j-1])**(.5 if j==1 else 1.))*support(a,j) for j in range(1,int(np.log2(d))+1))
        assert b<=128*S
        for j in [1,d//2,d]:
            for k in (1,2,3):
                y=np.linalg.svd(G[:,:j,:],compute_uv=False)[:,0]
                assert np.mean(y**(2*k))<=j*np.prod(np.arange(1,2*k,2))*(a@a)**k+1.e-9
print('35 noncommuting ensembles and 315 even moment bounds OK')
for q in [2,3]:
    w=np.arange(1,2001,dtype=float)
    ent=np.sum(w**(-3)*w**q)
    print('exp(k^q), q=',q,'unnormalized truncated layer entropy part',round(ent,6))
for i in [10,100,1000,10000]:
    x=1/np.arange(1,i+1,dtype=float)
    print('N, sum r, sum r^2, sum 1/i (sqrt example square)',i,round(x.sum(),7),round(x@x,7),round(x.sum(),7))
