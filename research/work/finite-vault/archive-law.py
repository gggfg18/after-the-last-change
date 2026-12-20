"""A finite archive starting blank. Run offline with Python 3, NumPy and SciPy."""
import numpy as np
from itertools import combinations
from scipy.linalg import null_space, toeplitz
from fractions import Fraction
from math import sqrt, ceil
rng=np.random.default_rng(1729)
def near(x,y):
    np.testing.assert_allclose(x,y,atol=4e-11,rtol=3e-11)
def construct(p,N):
    # Input table can have gaps in both axes. All probability ends by step L.
    L,M=p.shape
    near(p.sum(),1)
    m=[np.nonzero(p[:,a])[0][0]+1 for a in range(M)]
    slots=[N-j+1 for j in m]
    d=L+sum(slots)
    pos=np.cumsum([L]+slots[:-1])
    f=np.sqrt(p)
    X=np.zeros((L*M,L))
    for i in range(L): X[:(L-i)*M,i]=f[i:].ravel()
    _,R=np.linalg.qr(X,mode='reduced')
    x=np.zeros((d,L+1))
    x[:L,:L]=R
    E=np.eye(d)
    tail=[j+v-1 for j,v in zip(pos,slots)]
    active=[j for j in range(L,d) if j not in tail]
    V=np.column_stack((x[:,:L],E[:,active]))
    W=np.column_stack((x[:,1:]+E[:,pos]@f.T,E[:,np.array(active,dtype=int)+1]))
    near(V.T@V,W.T@W)
    U=np.column_stack((W,null_space(W.T)))@np.linalg.inv(np.column_stack((V,E[:,tail])))
    near(U.T@U,E)
    labels=np.repeat(np.arange(M+1),[L]+slots)
    return U,x[:,0],labels

def times(N):
    for k in range(1,N+1):yield from combinations(range(1,N+1),k)
def check(p,N):
    U,x,labels=construct(p,N)
    powers=[np.linalg.matrix_power(U,i) for i in range(N+1)]
    for ts in times(N):
        states={():x}
        old=0
        for t in ts:
            new={}
            for w,y in states.items():
                z=powers[t-old]@y
                for a in np.unique(labels):
                    h=z*(labels==a)
                    if h@h>1.e-19:new[w+(a,)]=h
            old=t
            states=new
        ideal={}
        for j,a in zip(*np.nonzero(p)):
            key=tuple((a+1 if t>j else 0) for t in ts)
            ideal[key]=ideal.get(key,0)+p[j,a]
        assert set(states)==set(ideal)
        for w,z in states.items():near(z@z,ideal[w])
    return 2**N-1
tot=0
for L,M,N in [(2,2,4),(4,1,5),(4,3,6),(6,2,7),(5,5,6)]:
    p=rng.random((L,M));p[p<.48]=0
    p[-1,:]+=.1
    tot+=check(p/p.sum(),N)
    tot+=check(np.eye(L)/L,N)
print("A1-A4: exact marginals for",tot,"nonempty schedules, 10 machines")
for p in [.05,.75,.98]:
    for n in range(2,13):
        X=(1-p)**(np.arange(n+1)/2)
        g=np.outer(X,X)
        E=p*g[:-1,:-1]
        near(g[:-1,:-1]-g[1:,1:],E)
        assert sum(np.linalg.matrix_rank(E[:k,:k],tol=1e-12) for k in range(1,n+1))==n
print("A5: scalar blank and every leading Gram rank, 33 horizons")

for rep in range(120):
    d=rng.integers(3,18);r=rng.integers(1,d);n=rng.integers(2,22)
    z=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    U=np.linalg.qr(z)[0]
    T=U[:r,:r];B=U[:r,r:]
    V=B/np.linalg.norm(B,axis=0)
    powers=[V]
    for i in range(n-1):powers.append(T@powers[-1])
    Y=np.array([p[:,0] for p in powers]).T
    C=toeplitz((Y.conj().T@Y)[:,0])
    assert np.linalg.eigvalsh(C-Y.conj().T@Y).min()>-1e-10
    for j in range(2):
        weights=rng.random(d-r) if j==0 else np.eye(d-r)[0]
        weights/=weights.sum()
        h=np.dot(weights,np.linalg.norm(B,axis=0)**2)
        w=np.dot(weights,np.linalg.norm(np.linalg.matrix_power(T,n-1)@B,axis=0)**2)
        assert r*(w*w+2*(h-w)-(h-w)**2)+1e-10 >= n*w*w
print("A6: 120 dilation matrices and 240 pure/mixed bounds")

eps=Fraction(1,100); u=Fraction(1,4)
c=[2*(u**j+eps)/((1-u)*u**j-eps)**2 for j in range(4)]
A=max(100*c[0],99*c[1])
assert A<1635 and u**4<eps<u**3
bounds=[]
for a,b,v,w in [(0,0,3856,10733),(eps,0,4432,9776),(0,eps,2631,6635)]:
    g=((1-u)*u**2-a)**2/(2*(u**2+eps))
    h=((1-u)*u**3-b)**2/(2*(u**3+eps))
    B=eps+g+h
    x=98*g;y=97*h
    for z in [v*B**2,Fraction(w,100)*B]:
        assert z<x+y or (z-x-y)**2<4*x*y
    bounds.append(200+(sqrt(x)+sqrt(y))**2/B)
assert ceil(min(bounds))==267
print("A7-A8: exact rational comparisons. Three vertices",np.round(bounds,6),"d >=",ceil(min(bounds)),"upper",4+sum(range(97,101)))
    

from math import isqrt
from itertools import product
def sqrt_lower(r):
    return Fraction(isqrt(r.numerator*10**24//r.denominator),10**12)
ps=[(1-u)*u**i for i in range(2,8)]
verts=[]
for tail in product(*[(0,j) for j in ps[2:]]):
    rest=eps-sum(tail)
    assert 0<rest<min(ps[:2])
    for err in [(0,0),(rest,0),(0,rest)]:
        z2=[(p-x)**2/(2*(u**(j+2)+eps)) for j,(p,x) in enumerate(zip(ps,err+tail))]
        D=sum(sqrt_lower((98-j)*v) for j,v in enumerate(z2))**2
        B=eps+sum(z2)
        assert D>83*B and D>1635*B**2
        verts.append(200+D/B)
assert len(verts)==48
print("A8: 48 rational vertex certificates, strengthened lower bound",ceil(min(verts)))

def cycle(M,r,N):
    # Fourier letter modes stored as columns. Powers of U are cyclic row shifts.
    d=1+r*M
    for a in range(M):
        E=np.zeros((d,r),complex)
        E[1:]=np.kron(np.exp(2j*np.pi*a*np.arange(M)/M)[:,None]/sqrt(M),np.eye(r))
        K=[E.conj().T@np.roll(E,i,axis=0) for i in range(N+1)]
        for delta in range(1,N):
            for t in range(r):
                k,b=divmod(t+delta,r)
                target=np.exp(-2j*np.pi*a*k/M)*np.eye(r)[b]
                assert np.linalg.norm(K[delta][:,t]-target)<=2*k/M+1e-10
        for ts in times(N):
            z=E[ts[0],:].conj()*sqrt(M)
            near(np.linalg.norm(z),1)
            for l,h in zip(ts,ts[1:]):z=K[h-l]@z
            assert 1-np.linalg.norm(z)**2<=4*((N-1)//r)/M+1e-10
    return M*(2**N-1)
print("A9-A10:",sum(cycle(*args) for args in [(5,2,8),(12,1,7),(23,4,8),(41,3,7)]),"schedule/letter pairs")
for M in (5,64,256):
    x=np.eye(M+1)[0];b=np.r_[0,np.ones(M)/sqrt(M)]
    U=np.eye(M+1)-np.outer(x-b,x-b)
    near(U@U@x,x)
    near(np.diag(U)[1:],1-1/M)
print("A11: three missed-reading counterexamples")
for N in range(2,14):
  for r in (1,2,4,N):
    d=N*(r+1);U=np.zeros((d,d))
    for i in range(N):
        k=N+r*i; j=(i+1)%N
        v=1/sqrt(N-i);c0=sqrt(1-1/(N-i))
        U[j,i],U[k,i],U[k,k+r-1],U[j,k+r-1]=c0,v,c0,-v
        for t in range(r-1):U[k+t+1,k+t]=1
    near(U.T@U,np.eye(d))
    x=np.eye(d)[0]
    for i in range(N):
        x=U@x
        k=N+i*r
        y=np.zeros_like(x);y[k:k+r]=x[k:k+r];x[N:]=0
        near(y@y,1/N)
        stay=(1-1/(N-i))**((N-1-i)//r)
        near((np.linalg.matrix_power(U,N-1-i)@y)[k:k+r]@ (np.linalg.matrix_power(U,N-1-i)@y)[k:k+r],stay/N)
        for _ in range(N-1-i):
            y=U@y;y[:k]=0;y[k+r:]=0
        near(y@y,stay/N)
print("A12: 48 uniform stopping machines, first entry and all-or-no subsequent checks")
