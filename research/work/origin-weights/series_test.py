"""Closed decompositions. Check bounds with the original operators, no sampled histories."""
import itertools as it
from math import sqrt
import numpy as np
from scipy.linalg import block_diag
from functools import reduce
rng=np.random.default_rng(64017)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]])
Z=np.diag([1.,-1.])
I=np.eye(2)
def close(a,b):
    np.testing.assert_allclose(a,b,atol=3e-10,rtol=2e-10)
def adj(a):return a.conj().T
def herm(a):return (a+adj(a))/2
def norm(a):return np.linalg.norm(a,ord='nuc')
def tensor(x):return reduce(np.kron,x)
def gammas(k):
    return [1j*tensor([Z]*j+[m]+[I]*(k-j-1)) for j in range(k) for m in (X,Y)]+[1j*tensor([Z]*k)]
def instrument(gs,p):
    d=len(gs[0]);W=[np.eye(d)]+gs
    U=sum(np.sqrt(t)*w for t,w in zip(p,W))
    return [np.sqrt(t)*w@adj(U) for t,w in zip(p,W)]
def checkcs(cs,rho,check_pairs=True):
    E=np.eye(len(rho))
    close(sum(cs),E)
    close(sum(adj(c)@c for c in cs),E)
    for i,c in enumerate(cs):
        z=c@rho@adj(c)
        close(z,z.trace()*rho)
        if check_pairs:
            for a in cs[:i]:
                close(herm(c@rho@adj(a)),0)
    if check_pairs and len(cs)<=8:
        for bits in it.product([False,True],repeat=len(cs)):
            s=sum((c for c,b in zip(cs,bits) if b),np.zeros_like(E))
            close(s@rho@adj(s),sum((c@rho@adj(c) for c,b in zip(cs,bits) if b),np.zeros_like(E)))
def bits(n):
    return list(it.product([0,1],repeat=n))
def single(G,probs):
    e=np.eye(len(G[0]));w=e
    out=[]
    for j,p in zip(G,probs):
        l=w@j@adj(w)
        v=(2*p-1)*e+2*sqrt(p*(1-p))*l
        k=[(e-v)/2,(e+v)/2]
        w=k[0]@w/sqrt(1-p)
        out.append(k)
    return out
def series(k,rho):
    n=len(k)
    pp=[[np.trace(c@rho@adj(c)).real for c in pair] for pair in k]
    cs=[reduce(np.matmul,[p[b] for p,b in zip(k,w)][::-1]) for w in bits(n)]
    q=[np.prod([p[b] for p,b in zip(pp,w)]) for w in bits(n)]
    ds=[norm(herm(cs[i]@rho@adj(cs[0])))/sqrt(q[i]*q[0]) for i,w in enumerate(bits(n)) if sum(w)>1]
    return cs,ds
j=[1j*t for t in (X,Y,Z)]
for k in range(1,5):
    z=gammas(k);d=2**k;m=len(z)+1
    p=np.arange(1,m+1,dtype=float);p/=p.sum()
    cs=instrument(z,p)
    checkcs(cs,np.eye(d)/d)
    close([np.trace(c@adj(c)).real/d for c in cs],p)
    if m==8:
        nodes=cs
        for depth in (3,2,1):
            old=nodes;nodes=[]
            for a,b in zip(old[::2],old[1::2]):
                pa=a+b
                new=[c@np.linalg.inv(pa) for c in [a,b]]
                checkcs(new,np.eye(d)/d)
                close(new[0]@pa,a);close(new[1]@pa,b)
                nodes.append(pa)
        close(nodes[0],np.eye(d))
print("Clifford capacity attained in dimensions 2,4,8,16; adaptive tree d=8 all grouped effects.")
for probs in ([.5,.5,.5],[.15,.86,.25]):
    checkcs(series(single(j[:2],probs),I/2)[0],I/2)
    sets=[j,[j[0],j[0],j[1]],[j[0],j[1],j[0]],[j[1],j[0],j[0]]]
    joint=[block_diag(*col) for col in zip(*sets)]
    k=single(joint,probs)
    cs,ds=series(k,np.eye(8)/8)
    checkcs(cs,np.eye(8)/8,False)
    close(ds,[.25]*4)
    print("Three fixed binary tests, actual trace defects",np.round(ds,6))
for _ in range(150):
    d=int(rng.integers(2,9));r=np.eye(d)/d
    z=[]
    for t in range(3):
        q=np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))[0]
        z.append(1j*(q*rng.choice([-1,1],size=d))@adj(q))
    k=single(z,rng.uniform(.1,.9,3))
    cs,ds=series(k,r)
    assert sum(ds)>=1-1.e-10
    # Perturb the original state, keeping both operator sum rules.
    y=rng.normal(size=d)+1j*rng.normal(size=d);y/=np.linalg.norm(y)
    rho=(1-1.e-10)*r+1.e-10*np.outer(y,y.conj())
    def mass(c):return np.trace(c@rho@adj(c)).real
    eps=max(sum(norm(c@rho@adj(c)-mass(c)*rho) for c in pair) for pair in k)
    a=min(mass(c) for pair in k for c in pair)
    M=1/sqrt(a);u=M*eps*sqrt(1+1/(a*(1-a)));v=(M+1)*u+eps/a
    e=0.
    for step in range(3):e=M*e+u+(M+1)*step*v
    bound=1-30*v-4*(M**3+1)*e
    assert .99<bound<=1.000001 and sum(series(k,rho)[1])>=bound-1e-10
print("150 deterministic random tests passed including perturbed inputs, RHS > .99.")
# Rademacher-like real coordinates for finite partitions of a tracial spin algebra.
for sizes in [[.1,.25,.3,.35],[1/6]*6]:
    m=len(sizes);g=gammas((m+1)//2);f=np.sqrt(sizes)
    d=len(g[0]);E=np.eye(d)
    cs=[p*E+sum(t*a for t,a in zip(f[i]*np.eye(m)[i]-p*f,g)) for i,p in enumerate(sizes)]
    checkcs(cs,E/d)
    A=sum(cs[:2]);p=sum(sizes[:2]);B=(A-p*E)/sqrt(p*(1-p))
    J=g[m]
    close(B@J+J@B,0)
    F=(E-1j*J)/2
    close(F@F,F)
    close(np.trace(F@A@F@adj(A))/(p*np.trace(F)),p)
print("Tracial spin partition: unaltered single states, identifiable pre/post relation.")
