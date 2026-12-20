"""C2-C11 deterministic checks. Run with python -B -W error thermal-writing.py."""
import itertools as it
from fractions import Fraction as F
from math import ceil, log, sqrt, exp, log1p
import numpy as np
from scipy.optimize import linprog


def phi(r):
    return .5*((1+r)*log1p(r)+(1-r)*log1p(-r)) if r<1 else log(2.)


def test_work():
    for r in [.01,.14,.5,.83,.99]:
        prev=5.
        for k in (20,100,500,2500):
            avg=0.
            for j in range(k):
                x=r*j/k
                dx=r*(j+1)/k-x
                avg-=.5*((1+x)*log1p(dx/(1+x))+(1-x)*log1p(-dx/(1-x)))
            # Positive finite-step excess over reversible price
            assert 0<avg<prev
            prev=avg
        assert .5*r*r<=phi(r)<=log(2)*r*r
    print('C2: isothermal preparation, 5 targets, 4 discretizations OK')


def density_opt(r):
    n=len(r)
    z=np.array(list(it.product([-1.,1.],repeat=n)))
    m=len(z)
    # Minimize the largest probability times support size.
    p=linprog(np.r_[np.zeros(m),1.],
              A_ub=np.vstack([np.c_[np.eye(m),-np.ones(m)/m],np.c_[-z.T,np.zeros(n)]]),
              b_ub=np.r_[np.zeros(m),-r],A_eq=np.array([np.r_[np.ones(m),0.]]),
              b_eq=[1.],bounds=(0,None),method='highs')
    assert p.success
    # Dual from C4, homogeneous denominator <= 1 via slack variables.
    dual=linprog(np.r_[-r,1.,np.zeros(m)],
                 A_ub=np.vstack([np.c_[z,-np.ones(m),-np.eye(m)],
                                 np.r_[np.zeros(n+1),np.ones(m)/m]]),
                 b_ub=np.r_[np.zeros(m),1.],bounds=[(0,None)]*n+[(None,None)]+[(0,None)]*m,
                 method='highs')
    assert dual.success and abs(p.fun+dual.fun)<3.e-8
    assert np.prod(1+r)+1.e-8>=p.fun>=exp(sum(map(phi,r)))-1.e-8
    return p.fun


def test_density():
    assert abs(density_opt(np.array([.5,.5]))-2)<1.e-9
    for n in range(1,8):
        for rs in (np.arange(1,n+1)/(n+1),1/np.arange(2,n+2),np.ones(n)/(4*sqrt(n))):
            L=density_opt(rs)
            if rs@rs<1/3:
                assert L<=1+sqrt(3*(rs@rs))+1.e-9
    print('C4-C5: 22 finite maximum-density primal/dual optima agree')


def V(x):
    # homogeneous, can be evaluated on subnormalized states
    return sum(abs(a-b) for i,a in enumerate(x) for b in x[:i])


def perm_check():
    for x in ([F(5,8),F(3,8)],[F(7,10),F(2,10),F(1,10)]):
        D=len(x)
        inp=[b/2 for b in x for _ in range(2)]
        for out in it.permutations(inp):
            u,v=out[:D],out[D:]
            assert V(u)+V(v)+abs(sum(u)-sum(v))<=V(x)
        assert V(x)<=D-1
        for k in range(8):
            r=x[0]-x[-1]
            xp=[(x[max(j-1,0)]+x[min(j+1,D-1)])/2 for j in range(D)]
            assert xp==sorted(xp,reverse=True) and V(xp)+r==V(x)
            x=xp
    print('C6-C7: 744 exact permutation inequalities and 16 reflecting updates OK')


def weighted_score(p,weights):
    v=np.zeros(len(p))
    for w in reversed(weights):
        y=np.sort(np.r_[v+w,v-w])[::-1]
        v=(y[::2]+y[1::2])/2
    return np.sort(p)[::-1]@v


def brute(p,weights):
    d=len(p)
    perms=np.array(list(it.permutations(range(2*d))))
    x=np.array(p)[None,:]
    scores=np.zeros(1)
    for w in weights:
        y=np.repeat(x,2,axis=1)[:,perms].reshape(-1,2*d)/2
        scores=np.repeat(scores,len(perms))+w*(y[:,:d]-y[:,d:]).sum(axis=1)
        x=y[:,:d]+y[:,d:]
    return scores.max()


def test_weighted():
    for v in it.product([0,1,2],repeat=3):
        p=[.75,.25]
        assert abs(brute(p,v)-weighted_score(p,v))<1.e-9
    p=[.77,.19,.04]
    for v in [(1,3),(.3,2.),(1.,1.)]:
        assert abs(brute(p,v)-weighted_score(p,v))<1.e-9
    print('C8: backward rule vs all nonadaptive permutation schedules, 30 tests OK')


def test_free_energy():
    for d in [2,3,5,12,30]:
        a=d+1-2*np.arange(1,d+1)
        for lam in [1.e-3,.01,.1,.5,2.]:
            q=np.exp(lam*a)
            q/=sum(q)
            info=q@np.log(d*q)
            dual=(info+np.log(np.sinh(d*lam)/(d*np.sinh(lam))))/lam
            assert abs(dual-V(q))<1.e-10
            for trial in (.007,.07,.24,.9):
                bound=(info+np.log(np.sinh(d*trial)/(d*np.sinh(trial))))/trial
                assert bound>=V(q)-1.e-10
    print('C8: exact free-energy envelope, 25 tilted spectra and 100 dual bounds OK')


def test_growing():
    rng=np.random.default_rng(918183)
    for _ in range(160):
        d=int(rng.integers(1,12))
        D=int(rng.integers(1,12))
        p=rng.random(d)
        p/=p.sum()
        # Columns sum to 1, rows sum to d/(2*D)
        M=np.zeros((2*D,d))
        for _ in range(3):
            a=rng.permutation(np.repeat(np.arange(2*D),d))
            np.add.at(M,(a,np.tile(np.arange(d),2*D)),1/(3*2*D))
        y=M@p
        u,v=y[:D],y[D:]
        r=abs(sum(u)-sum(v))
        assert abs(sum(y)-1)<1.e-10
        assert (V(u)+V(v)+r/2)/D<=V(p)/d+1.e-10
        if D%d==0:
            assert (V(u)+V(v)+r)/D<=V(p)/d+1.e-10
    print('C9: 160 scaled balance maps including nonintegral ratios OK')


def write_step(p,r,b):
    D=len(p)
    m=ceil(2*D*r/b)
    assert 1<=m<=D//2
    acc=p[:m].sum()-p[-m:].sum()
    assert acc>=r-1.e-12
    theta=r/acc
    # Enter a new fair cell and swap plus/minus pairs independently of past output.
    pos=p/2
    neg=p/2
    delta=theta*(p[:-m]-p[m:])/2
    pos[m:]+=delta
    neg[:-m]-=delta
    assert abs(pos.sum()-neg.sum()-r)<1.e-11
    p1=np.sort(pos+neg)[::-1]
    w=(D+1-2*np.arange(1,D+1))/D
    assert p1@w>=p@w-2*r*r/b-r/D-1.e-10
    assert abs(p1.sum()-1)<1.e-10 and p1[-1]>=-1.e-11
    return p1


def test_construction():
    for n in (1,7,23,64,100,256):
        d=2*ceil(sqrt(n))
        p=np.r_[np.full(d//2,2/d),np.zeros(d//2)]
        for _ in range(n):
            p=write_step(p,1/(4*sqrt(n)),1.)
        assert V(p)/d>=.25-1.e-10
    # Exact infinite schedule for b=1: r_n=1/(16n), D_n=2^{4+floor(log2 n)}.
    # The dyadic blocks give sum r_n/D_n <= 1/128, sum r_n^2 <= 1/128.
    p=np.array([1.,0.])
    for n in range(1,513):
        D=2**(n.bit_length()+3)
        if D>len(p):
            factor=D//len(p)
            p=np.repeat(p,factor)/factor
        p=write_step(p,1/(16*n),1.)
        # V by sorted spectrum, no quadratic array
        assert (p@(D+1-2*np.arange(1,D+1)))/D>=.25-1.e-9
    print('C10-C11: one-bit store with varying swap spans and 512 expanding steps OK')


if __name__=='__main__':
    test_work()
    test_density()
    perm_check()
    test_weighted()
    test_free_energy()
    test_growing()
    test_construction()
