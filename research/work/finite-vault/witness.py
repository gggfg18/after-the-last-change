"""External witness and finite permutations, E1-E6."""
from itertools import permutations,product
from fractions import Fraction
from math import ceil
import numpy as np
from scipy.optimize import linprog
rng=np.random.default_rng(189)
def cost(S,n):
    d=int(None in S)
    for a in {w[1] for w in S if w}:
        dates=[j[0] for j in S if j and j[1]==a]
        d+=n+1+max(dates)-min(dates)
    return d
# All word sets obtainable by relabeling cycles. Enumerate possible permutations explicitly.
def attainable(n,d,q):
    systems=set()
    for nb in range(1,d+1):
        lab=[0]*nb+list(range(1,q+1))
        if len(lab)>d:continue
        for extra in product(range(1,q+1),repeat=d-len(lab)):
            if tuple(sorted(extra))!=extra: continue
            a=lab+list(extra)
            for perm in permutations(range(d)):
                out=set()
                for start in range(nb):
                    now=start; w=[]
                    for _ in range(n):
                        now=perm[now]
                        w.append(a[now])
                    if not any(w):out.add(None)
                    else:
                        t=next(j for j,b in enumerate(w) if b)
                        if len(set(w[t:]))==1:out.add((t+1,w[t]))
                systems.add(frozenset(out))
    return systems
for n,q,dmax in [(2,2,6),(3,1,5)]:
    allwords=[(j,a) for j in range(1,n+1) for a in range(1,q+1)]+[None]
    models=[set()]+[attainable(n,d,q) for d in range(1,dmax+1)]
    for d in range(1,dmax+1):
        assert all(cost(S,n)<=d for S in models[d])
    for bits in product([0,1],repeat=len(allwords)):
        S={w for w,b in zip(allwords,bits) if b}
        if not S or cost(S,n)>dmax:continue
        # Reindex absent letters first.
        letters=sorted({w[1] for w in S if w})
        good={(w[0],letters.index(w[1])+1) if w else None for w in S}
        assert any(good<=M for M in attainable(n,cost(S,n),len(letters)))
print("E1-E2: full enumeration through six positions for two steps and five for three steps.")
for rep in range(60):
    n=6; d=12; q=5
    U=np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))[0]
    T=U[:q,:q]; R=[np.arange(q,8),np.arange(8,12)]
    w=np.zeros((2,n))
    for a,rows in enumerate(R):
        C=U[rows,:q]; S=U[np.ix_(rows,rows)]
        for j in range(n):
            v=rng.normal(size=(q,3))+1j*rng.normal(size=(q,3)); v/=np.linalg.norm(v)
            w[a,j]=np.linalg.norm(np.linalg.matrix_power(S,n-1-j)@C@np.linalg.matrix_power(T,j)@v)**2
        assert np.maximum.accumulate(w[a]).sum()<=len(rows)+1e-9
    assert np.maximum.accumulate(w[:,::-1],axis=1).sum()<=q+1e-9
p=Fraction(99,100)-Fraction(1,4)**100-Fraction(63,64)
assert ceil(101*(3+p/Fraction(3,256)))==352
assert 101*99==9999 and Fraction(63,64)+Fraction(1,4)**100 <Fraction(99,100)<Fraction(255,256)
print("E3-E4: 60 mixed-state tests. Exact weighted threshold gives 352 to 404. Uniform target gives 9999.")
for n,m in [(2,2),(3,2),(3,3),(4,2)]:
    targets=[(j,a) for a in range(m) for j in range(1,n+1)]
    SS=[[w for w,yes in zip(targets,bits) if yes] for bits in product([0,1],repeat=len(targets))]
    choices=[(a,l,r) for a in range(m) for l in range(1,n+1) for r in range(l,n+1)]
    c=np.array([n+1+r-l for a,l,r in choices])
    blocks=np.array([[int(a==b) for a,l,r in choices] for b in range(m)])
    for _ in range(9):
        p=rng.random(len(targets)); p/=p.sum()
        p=dict(zip(targets,p))
        goal=rng.uniform(.20,.99)
        exact=min(cost(s,n) for s in SS if sum(p[w] for w in s)>=goal)
        income=np.array([sum(p[j,a] for j in range(l,r+1)) for a,l,r in choices])
        lp=linprog(c,A_ub=np.vstack((blocks,-income)),b_ub=np.r_[np.ones(m),-goal],method="highs")
        assert lp.success and lp.fun-1e-8<=exact<=lp.fun+2*n+1e-8
print("E5-E6: 36 interval programs against exhaustive choices.")
