"""Checks of the sequential identities, with exact-model counterexamples.
Small systems test the algebra. Separability of an infinite orbit needs a proof.
"""
import itertools
import numpy as np
from numpy.linalg import norm, qr
rng=np.random.default_rng(904)
def unit(n):
    a=rng.standard_normal((n,n))+1j*rng.standard_normal((n,n))
    return qr(a)[0]
def sq(x):
    return norm(x)**2
def effect(n):
    u=unit(n)
    d=rng.uniform(size=n)
    return (u*d)@u.conj().T,(u*np.sqrt(d))@u.conj().T
count=0
for n in [2,3,7,25]:
    I=np.eye(n)
    for j in range(25):
        xi=unit(n)[:,0]*rng.uniform()
        a,b=unit(n)[:,:n//2],unit(n)[:,:n//2]
        P,Q=a@a.conj().T,b@b.conj().T
        fail=sq((I-Q)@P@xi)+sq(Q@(I-P)@xi)
        assert abs(fail-sq((P-Q)@xi))<1e-13
        E,_=effect(n)
        F,L=effect(n)
        real=sq(L@E@xi)-sq(L@(I-E)@xi)+sq(L@xi)
        assert abs(sq(E@xi)+sq(F@xi)-real-sq((E-F)@xi))<1e-13
        count+=1
print('H10 projective and unsharp identities',count)
def op(d):
    return np.array([[1,np.exp(-1j*d)],[np.exp(1j*d),1]])*.5
zero=np.array([1.,0.])
plus=np.ones(2)/np.sqrt(2.)
I=np.eye(2)
p=op(0)
for d in np.linspace(0,2*np.pi,301):
    q=op(d)
    exact=sq((I-q)@p@zero)+sq(q@(I-p)@zero)
    assert abs(exact-np.sin(d/2)**2)<1e-13
    assert abs(sq(q@zero)-.5)<1e-13
    assert abs(sq(q@zero)*sq((I-p)@zero)+sq((I-q)@zero)*sq(p@zero)-.5)<1e-13
print('H9 H11 rotation and reset',301)
def root(M):
    d,u=np.linalg.eigh(M)
    return (u*np.sqrt(np.maximum(d,0)))@u.conj().T
eye=I/2
examples=[(plus,[eye,eye,np.diag([1,0]),eye,eye]),(zero,[np.diag([.5,0])]*2+[p,eye,eye])]
count=0
for init,L in examples:
    ops=[[root(E),root(I-E)] for E in L]
    for actions in itertools.product([-1,0,1],repeat=len(ops)):
        y=init
        for j,k in enumerate(actions):
            if k!=-1:
                y=ops[j][k]@y
        assert abs(sq(y)-2.**(-len(actions)+actions.count(-1)))<1e-13
        count+=1
assert abs(sq(ops[2][0]@ops[2][0]@zero)-.5)<1e-13
print('H11 strictly increasing outcomes with and without exceptional point',count)
# H12: use a finite initial segment of the dense table.
table=[.5,.2,.8,.15,.9]
def label(J):return next(j for j,x in enumerate(table) if J[0]<x<J[1])
def prob(intervals,bits):
    vec=np.zeros(32)
    vec[0]=1
    for J,sign in zip(intervals,bits):
        k=label(J)
        vec=(vec+sign*vec[np.arange(32)^(1<<k)])/2
    return sq(vec)
for signs in itertools.product([-1,1],repeat=3):
    assert abs(prob([(.1,.3),(.4,.6),(.7,.9)],signs)-.125)<1e-14
assert abs(prob([(.1,.6),(.4,.9)],[1,1])-.5)<1e-14
assert abs(prob([(.1,.4),(.3,.9)],[1,1])-.25)<1e-14
print('H12 all eight disjoint outcomes and two overlapping arrangements passed')
