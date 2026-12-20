"""Finite checks for W1 to W5."""
from itertools import combinations,product
from fractions import Fraction as F
from math import ceil, log, factorial
import numpy as np
for k in range(1,10):
  L=k-.2
  # logarithmic bins of length <=1, covering radius .5
  centers=(np.arange(k)+.5)*L/k
  if k>1:assert L/(k-1)>1
  for p in [F(1,10),F(1,4),F(1,2),F(3,4),F(7,8),F(1)]:
    d=max(1,p*k)
    lo,hi=int(d),ceil(d)
    picks={lo:F(1)} if lo==hi else {lo:hi-d,hi:d-lo}
    hits=np.zeros(k)
    avg=F(0);worst=0
    for m,prob in picks.items():
      subsets=list(combinations(range(k),m))
      for chosen in subsets:
        mass=prob/len(subsets)
        sequence=[max([j for j in chosen if j<=i],default=chosen[0]) for i in range(k)]
        for i in chosen:
          assert sequence[i]==i
          assert max(abs(centers[i]-j*L/k) for j in [i,i+1])<=.5000001
          hits[i]+=float(mass)
        n=sum(i!=j for i,j in zip(sequence,sequence[1:]))
        avg+=mass*n;worst=max(worst,n)
    assert min(hits)>=float(p)-1e-12
    assert avg==max(0,p*k-1) and worst==ceil(p*k)-1
for k in range(2,7):
  histories=np.array(list(product(range(3),repeat=k)))
  w=np.arange(1,len(histories)+1,dtype=float);w/=w.sum()
  joint=np.array([[(w*(histories[:,j]==v)).sum()/k for v in range(3)] for j in range(k)])
  opt=joint.max(axis=0).sum()
  if k<=4:
    assert abs(opt-max(sum(joint[g[i],i] for i in range(3)) for g in product(range(k),repeat=3)))<1e-12
  assert k*opt <= sum(len(set(row))*p for row,p in zip(histories,w))+1e-10
  # A single permanent update, including before the first or after the last
  mass=np.arange(1,k+2,dtype=float);mass/=mass.sum()
  by_age=mass.cumsum()[:k]
  assert abs(by_age.max()+(1-by_age).max()-(1+mass[1:k].sum()))<1e-12
print("W1-W4 finite checks OK")
for n in range(2,80):
  u=factorial(n-1)**3
  assert sum(i*(i**3-1)*factorial(i-1)**3 for i in range(2,n))<=n*u
  assert F(n*u,n**3*u)==F(1,n*n)
print("W5 path budgets OK")
