"""Extra checks for LR04, LR08, LR41 and LR44–48. No trajectories supplied to proofs."""
from fractions import Fraction as R
from math import sin, cos, exp, pi
from itertools import product
from cmath import exp as cis
import random
rng=random.Random(410)
def response(t,u,H,k):
    w=lambda x:(1-exp(-H*x))/H if H else x
    z=w(u)-w(t)
    return (sin(k*z)/k if k else z)*exp(-H*(u+t))
for H,k in product((0.,.25,1.),(0.,1.,6.)):
    exact=(1-exp(-6*H))/(3*H) if H else 2
    for exponent in (1,2,4):
        err=[]
        for n in (128,256,512,1024):
            t=[2*(i/n)**exponent for i in range(n+1)]
            c=[response(a,b,H,k) for a,b in zip(t,t[1:])]
            assert min(c)>0
            err.append(abs(sum(c)-exact))
        assert err[-1]<1e-10 or .24<err[-1]/err[-2]<.26
for _ in range(1000):
    theta=rng.uniform(-5,5)
    z=rng.random()*cis(1j*rng.uniform(-pi,pi))
    left=sum((1-(cis(.5j*theta)*w).real)/4 for w in [z,z.conjugate()])
    assert left+1e-12>=(1-abs(cos(theta/2)))/2
print('27 nonlinear partition families and 1000 Weyl interval pairs passed.')
# Three controlled, time-ordered displacements, then the two hypotheses.
for a,b in [(.1,.3),(.3,.6),(1.2,2.1),(1.7,6.3)]:
    A=cis(1j*(a+b))
    B=-cis(1j*a)-cis(1j*b)
    g=sin(b-a)
    phase=[]
    for h in (a,b):
        w=[A,cis(1j*h)*B,cis(2j*h)]
        assert abs(sum(w))<1e-13
        c=sum((z.conjugate()*y).imag for i,z in enumerate(w) for y in w[:i])
        phase.append(cis(-.5j*pi*c/abs(g)))
    assert abs(sum(phase))<1e-12
print('Four double-wait protocols have zero final displacement and opposite phase.')
def S(x,y):
    return sum(x[i]*y[i+1]-x[i+1]*y[i] for i in (0,2))
vectors=list(product(range(-1,2),repeat=4))
f=(1,0,0,0)
u=(0,1,0,0)
for v in vectors:
    root=-R(S(f,v),S(f,u))
    assert S(f,[a+root*b for a,b in zip(v,u)])==0
    for w in vectors:
        if any(v) and any(w):
            assert any(S(v,p)*S(w,p) for p in vectors)
        s=S(v,w)
        if not s:continue
        limit=pi/(3*abs(s))
        close=R(int(limit*1000000),1000000)
        assert 2*abs(sin(close*s/2))<=1
        assert 2*abs(sin((close+R(1,1000000))*s/2))>1
print('6561 vector pairs, kernel comparisons and first rational threshold crossing brackets passed.')
