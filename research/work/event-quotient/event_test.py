"""Finite audits of F, I, J and K. They do not certify regularity at all orders."""
import math
from fractions import Fraction as F
import numpy as np

def distribution():
    # discrete transverse samples, weights absorb c; compare before/after cancellation
    b=np.array([0,3,0,9,4,0,6,0,0,0,15,12])
    d=np.arange(1,len(b)+1)
    tape=np.zeros((len(b),21),int)
    tape[:,0]=d
    tape[np.arange(len(b)),b]-=d
    assert np.abs(tape).sum()==2*d[b>0].sum()
    for h in [1.,.5,.25,.125,.0625,.001]:
        # Y=1 on a central zero interval of width b. Outside it radius h suffices.
        # The area between two triangles with equal integrals measures cancellation.
        t=np.r_[-np.arange(0.,1.01,.01)[::-1]*h,np.arange(1.,101)*h/100.]
        v=np.maximum(1.-np.abs(t/h),0.)
        assert abs(np.abs(np.diff(v)).sum()-2.)<1.e-12
    print('F: 12 fibres, 6 windows, distribution masses agree')

def record():
    for j in range(2,34):
        z=F(1,2**j)
        a=2**(2*j)
        # q=exp(-1/z^2), d1=z^2, d2=q. Avoid evaluating overflowing exp(a).
        assert math.isclose(float(z**2),1/a)
        assert -a-2*(-a)>0
        for k in range(1,6):
            if j>=6: assert -a+k*math.log(a)<-a/2
        for alpha in [1,2,3,5]:
            m=7
            n=math.ceil(m/alpha)
            assert (z**alpha)**n<=z**m
    print('I: 32 scales, power inclusions and strict exponential example')

def positive_kinetic():
    # mimetic adjoint difference on a closed spatial grid, including vanishing lapses
    rng=np.random.default_rng(164)
    for n in [7,31,127]:
        for eta in [1.,1.e-4,1.e-9]:
            q,v,N,potential=rng.normal(size=(4,n))
            N=np.abs(N)
            N[::2]=0
            grad=lambda x:np.roll(x,-1)-x
            div=lambda x:x-np.roll(x,1)
            a=grad(q)
            w=N*potential*q/eta
            r=N*v
            # dE/dt after cancellation of w terms, check summation by parts
            lhs=np.sum(v*div(N*a)+a*grad(r))
            rhs=np.sum(a*np.roll(v,-1)*grad(N))
            assert abs(lhs-rhs)<1.e-11
            assert np.all(np.isfinite(w))
    print('J: discrete adjoint cancellation at 9 grid/kinetic settings')

def approximate():
    # K4 one family of regular representatives, with common past and damped slope.
    t=np.linspace(0.,2.2,20001)
    dt=t[1]
    def h(x):
        y=np.zeros_like(x)
        pos=x>0
        y[pos]=np.exp(-1/x[pos]**2)
        return y
    def step(x):return h(x)/(h(x)+h(1-x))
    vv=h(t)
    ss=h(t-.75)
    for eps in [.1,.01,.001]:
        d=.08
        chi=step(t/d-1)
        w=ss+eps*vv
        d0=(1-chi)*vv+chi*w
        a=np.sum((d0-w)*dt)
        cutoff=step((t-1.4)/.5)
        D=d0-a*np.gradient(cutoff,dt)
        assert D.min()>=0 and D[t>.1].min()>0
        assert np.max(np.abs(np.cumsum((D-w)*dt)[t>=2.]))<1.e-12
    print('K: 3 joins checked on 20001 nodes')

if __name__=='__main__':
    distribution()
    record()
    positive_kinetic()
    approximate()
