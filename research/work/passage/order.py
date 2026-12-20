"""Finite checks for the present, time order and partial-order growth."""
from collections import Counter,deque
from itertools import product,combinations,permutations
from math import sinh,cosh,tanh
from fractions import Fraction as Q
from scipy.integrate import quad
import numpy as np

def stats(r):
    l=sum(r[i]>=r[3+j] for i in range(3) for j in range(3) if i!=j)
    n=sum(r[3+i]<=r[i] for i in range(3))
    return n,l
legal,alltables,worst=Counter(),0,0
for r in product(range(6),repeat=6):
    if len(set(r))!=1+max(r):continue
    alltables+=1
    n,l=stats(r)
    assert l>=n*(n-1)//2
    if l==0:
        worst=max(worst,n)
        legal[(max(r)+1,n)]+=1
assert alltables==4683 and sum(legal.values())==223
assert worst==1 and legal[(6,1)]==12 and legal[(6,0)]==36
print("Six-event order types:",alltables,"causal:",sum(legal.values()),"strict:",legal[(6,1)]+legal[(6,0)],"max reversals",worst)
print("Frequencies (number of levels,reversals)",sorted(legal.items()))

def sym(seq):
    for perm in permutations(range(3)):
        items=[perm[k%3]+3*(k//3) for k in seq]
        yield [items.index(i) for i in range(6)]
# A1,A2,A3,B1,B2,B3 are 0 to 5
T=list(sym([1,2,3,0,4,5]))
U=list(sym([2,3,0,4,1,5]))
assert all(stats(r)==(1,0) for r in T) and all(stats(r)==(2,1) for r in U)
for k in range(101):
    p=Q(k,200)
    def prob(i,j):
        return ((1-p)*sum(r[i]<r[j] for r in T)+p*sum(r[i]<r[j] for r in U))/6
    e=max(abs(prob(i,i+3)-prob(i+3,i)) for i in range(3))
    q=[prob(i+3,j) for i in range(3) for j in range(3) if i!=j]
    assert set(q)=={p/6} and e+4*q[0]==Q(1,3)
print("Sharp finite error tradeoff verified for 101 rational mixtures.")
# Compute overlap directly using the volume inside both hyperbolic balls
def volume(h):return (sinh(2*h)-2*h)/4
def analytic(h,x):
    if x>=2*h:return 1.
    return (tanh(x/2)*(cosh(2*h)+1)-x)/(sinh(2*h)-2*h)
def angular(r,h,x):
    w=(cosh(x)*cosh(r)-cosh(h))/(sinh(x)*sinh(r))
    return min(1.,max(0.,(1-w)/2))*sinh(r)**2
errs=[]
for x in [.07,.3,1.,2.,4.]:
    for h in [.2,.5,1.,2.,3.,4.,8.]:
        v=quad(angular,0,h,args=(h,x),points=[abs(h-x)] if 0<abs(h-x)<h else [],epsabs=1e-12,epsrel=1e-12)[0]
        d=1-v/volume(h)
        assert tanh(x/2)<d<=1.+1e-13
        errs.append(abs(d-analytic(h,x)))
assert max(errs)<1e-11
print("Boosted ball intersection checks",len(errs),"max residual",max(errs))
# Every labelled poset with 5 vertices is isomorphic to one whose arrows have i<j.
L=list(range(5))
pairs=list(combinations(L,2))
perms=list(permutations(L))
orders={p:frozenset(combinations(p,2)) for p in perms}
def closure(arrows):
    s=set(arrows)
    for k in L:
        s|={(i,j) for i in L for j in L if (i,k) in s and (k,j) in s}
    return frozenset(s)
all_rel={closure([p for p,y in zip(pairs,mask) if y]) for mask in product((0,1),repeat=len(pairs))}
assert len(all_rel)==357
def check(R):
    valid={p for p in perms if R<=orders[p]}
    assert valid
    root=tuple(L)
    adjacency={}
    for p in valid:
        edges=[]
        for k in range(4):
            q=p[:k]+(p[k+1],p[k])+p[k+2:]
            if q in valid:
                assert (p[k],p[k+1]) not in R and (p[k+1],p[k]) not in R
                edges.append(q)
        adjacency[p]=edges
    for root in valid:
        seen={root:0}
        queue=deque([root])
        while queue:
            a=queue.popleft()
            for q in adjacency[a]:
                if q not in seen:
                    seen[q]=seen[a]+1
                    queue.append(q)
        assert len(seen)==len(valid)
        for x,m in seen.items():
            assert m==len(orders[root]-orders[x])
    return len(valid)**2
count=sum(check(r) for r in all_rel)
print("Canonical 5-point posets",len(all_rel),"ordered extension pairs",count)
def operators(k,h):
    p=np.array([1.,0.])
    flip=np.array([[0.,1.],[1.,0.]])
    reset=np.array([[1.,k],[0.,1.-k]])
    read=np.array([[1.-h,h],[h,1.-h]])
    return read@reset@flip@p,read@flip@reset@p
for i in range(101):
    for j in range(51):
        p,q=operators(i/100,j/100)
        assert abs(.5*np.maximum(p,q).sum()-(1+i/100*(1-2*j/100))/2)<1e-14
print("All 5151 write/flip/readout parameter pairs passed.")

