"""Finite checks for unordered tree and slab grounds. No simulated dynamics.
Only NumPy and the standard library are needed. Run with python -B -W error.
"""
from itertools import product
from math import exp, log, log1p, comb
import numpy as np


def bits(m):
    return ((np.arange(1 << m)[:, None] >> np.arange(m)) & 1).astype(np.int64)


def tree_check():
    """One exterior branch of a 3-regular tree with a permanently occupied parent."""
    b, J = 2, 7
    n = 2**4 - 1
    y = bits(n)
    parent = np.column_stack([np.ones(len(y), dtype=int), y[:, (np.arange(1, n)-1)//b]])
    outgoing = b*y[:, n//2:].sum(axis=1)
    cuts = abs(y-parent).sum(axis=1)+outgoing
    births = ((1-parent)*y).sum(axis=1)
    for h in (4, 7, 9):
        e = J*(cuts-1)-h*y.sum(axis=1)
        assert np.array_equal(e, (J*(b-1)-h)*y.sum(axis=1)+2*J*births)
        if h == J:
            assert np.array_equal(e == 0, (y<=parent).all(axis=1))
            # Each site contributes the choice of an empty tree or two arbitrary subtrees.
            count = 1
            for _ in range(4):
                count = 1+count**b
            assert sum(e == 0) == count
    print("Pinned branch: all 32768 configurations, 677 zero-energy prefixes at threshold.")
    assert count == 677


def slab_check():
    # Horizontal star of root and three neighbours, layers 1,...,3.
    # Each leaf has two horizontal exterior neighbours, the root has none.
    q, J, width, H = 3, 5, 4, 3
    Y = bits(width*H).reshape(-1, H, width)
    ones = np.ones((len(Y), 1, width), dtype=int)
    num = Y.sum(axis=(1,2))

    def energy(states, h, side, top):
        hor = abs(states[:,:,1:]-states[:,:,:1]).sum(axis=(1,2))
        hor += 2*abs(states[:,:,1:]-side).sum(axis=(1,2))
        vert = abs(np.diff(np.concatenate([ones, states, top*ones],axis=1),axis=1)).sum(axis=(1,2))
        return J*(hor+vert)-h*states.sum(axis=(1,2))

    witnesses = 0
    for h in (2, 5, 8):
        lam = J*(q-2)
        for profile in product([0,1], repeat=H+1):
            s = np.array(profile[:H])[None,:,None]
            top = profile[H]
            states = s ^ Y
            E = energy(states,h,s,top)
            # Direct interval/runs formula, with transverse component count from the star.
            components = num-(Y[:,:,:1]*Y[:,:,1:]).sum(axis=(1,2))
            base = (1,)+profile
            dv = np.zeros(len(Y),dtype=int)
            Z = np.concatenate([0*ones, Y, 0*ones],axis=1)
            for i in range(H+1):
                dv += (1-2*(base[i]!=base[i+1]))*abs(Z[:,i]-Z[:,i+1]).sum(axis=1)
            rhs = lam*num+2*J*components+J*dv-h*(Y*(1-2*s)).sum(axis=(1,2))
            assert np.array_equal(E-E[0],rhs)
            if all(base[i]>=base[i+1] for i in range(H+1)) and h<=lam:
                assert min(E[1:])-E[0]>=2*J
            if h == lam and any(base[i]<base[i+1] for i in range(H+1)):
                # A zero run has length at most three, so four adjacent sites suffice.
                assert min(E)<E[0]
            witnesses += len(Y)
    # Critical block size: floor(10/3)+1=4, no 1-,2-,3-site gain in an empty exterior.
    E = energy(Y,8,0,0)
    assert min(num[E<E[0]])==4
    assert E.argmin()==len(E)-1 and sum(E==E.min())==1
    # Every other exterior can only increase the energy cost of a hole in the full solution.
    # Independently check all 2^10 assignments of the adjacent exterior bits for layer 1.
    layer = bits(4)
    ext = bits(10)
    inner = J*abs(layer[:,1:]-layer[:,:1]).sum(axis=1)-8*layer.sum(axis=1)
    inner += J*(4-layer.sum(axis=1))
    cost = inner[:,None]+J*abs(layer[:,None,[1,1,2,2,3,3,0,1,2,3]]-ext[None,:,:]).sum(axis=2)
    assert np.all(cost[:-1]>cost[-1])
    print("Slab: %d profile/field/flip checks; m*=4; all 1024 exterior assignments pass."%witnesses)


def ratio(beta,q,L,alpha=0.):
    eps = exp(-2*beta)
    a = exp(-alpha)
    r = eps*a
    for _ in range(L):
        r = eps*a*((1+r/eps)/(1+r))**(q-1)
    return eps*a*((1+r/eps)/(1+r))**q


def finite_thermal():
    # Compare direct enumeration to the cavity recursion on balls of radius 1 and 2.
    q=3
    for L in (0,1):
        n=1+q*(2**(L+1)-1)
        y=bits(n)
        par=[0]*q + ([1,1,2,2,3,3] if L else [])
        edges=abs(y[:,1:]-y[:,par]).sum(axis=1)+2*y[:,-q*2**L:].sum(axis=1)
        for beta,alpha in product((.8,1.4,2.7),(.0,.6,1.4)):
            weights=np.exp(-beta*edges + (beta*(q-2)-alpha)*y.sum(axis=1))
            direct=weights[y[:,0]==1].sum()/weights[y[:,0]==0].sum()
            assert abs(direct/ratio(beta,q,L,alpha)-1)<1e-12
    print("Finite Gibbs odds: direct enumeration agrees with tree recursion in 18 cases.")
    # Critical field h=J(q-2), J=1. First radius with majority response.
    for beta in (2,8,32,64):
        L=0
        while ratio(beta,3,L)<1:
            L+=1
        M=1+3*(2**(L+1)-1)
        assert M*log(2)>=2*beta and M<32*beta
        print("beta=%2d: first majority response radius=%d, sites=%d"%(beta,L+1,M))
    # Asymptotic first-order window on a horizontal ball with lower face fixed and top empty.
    for b in (2,3,4):
        star=b*log(b)-(b-1)*log(b-1)
        beta=12
        assert ratio(beta,b+1,25,star-.1)>1e8
        assert ratio(beta,b+1,25,star+.1)<1e-8
        # The generating series of rooted b-ary connected subtrees.
        catalan=[0]+[comb(b*n,n)//((b-1)*n+1) for n in range(1,19)]
        # Truncated arrays of Python integers avoid any overflow.
        arr=np.array(catalan,dtype=object)
        arr[0]=1
        C=np.array([1],dtype=object)
        for _ in range(b):
            C=np.convolve(C,arr)[:18]
        assert list(C)==catalan[1:]
        # The strict upper side permits a finite supersolution to the block-tree bound.
        a=exp(-star-.1)
        u=exp(.1/4)-1
        z=a*(1+u)**2
        assert z<exp(-star)
        assert exp(-2*beta)*z*(1+1/(b-1))**(b+1)<u
    print("First-order window: b=2,3,4; rooted animal counts and both strict sides verified.")


def window_tie():
    # Direct enumeration on stars times layers. Check first-layer conditional
    # odds individually, not just average root magnetizations.
    checked=0
    for b in (2,3,4):
        q=b+1
        width=q+1
        t=1/(b-1)
        a=t/(1+t)**b
        for H in (1,2,3):
            Y=bits(width*H).reshape(-1,H,width)
            N=Y.sum(axis=(1,2))
            hor=abs(Y[:,:,:1]-Y[:,:,1:]).sum(axis=(1,2))+b*Y[:,:,1:].sum(axis=(1,2))
            vert=(1-Y[:,0]).sum(axis=1)+Y[:,-1].sum(axis=1)-width
            vert+=abs(np.diff(Y,axis=1)).sum(axis=(1,2))
            defect=hor+vert-(b-1)*N
            assert (defect>=0).all() and (defect%2==0).all()
            for beta in (.1,1.,3.):
                eps=exp(-2*beta)
                root_bound=eps*t*(1+t)/(1+eps*t)
                prob_bound=root_bound/(1+root_bound)
                assert 1+root_bound <= (1+eps*t)**b
                weights=np.exp(-beta*defect)*a**N
                probs=(weights@Y.reshape(-1,width*H))/weights.sum()
                assert max(probs)<=prob_bound+1e-14
                # Site index 0 is the centre of the first star; the low bits encode this star.
                sums=weights.reshape(-1,1<<width).sum(axis=0)
                if H>1:
                    nxt=(weights*Y[:,1,0]).reshape(-1,1<<width).sum(axis=0)
                else:
                    nxt=np.zeros_like(sums)
                for absent in range(0,len(sums),2):
                    present=absent+1
                    p=nxt[present]/sums[present]
                    odds=sums[present]/sums[absent]
                    base=a*eps**(1-int(absent).bit_count())
                    assert abs(odds/base-1/(1-(1-eps)*p))<1e-10
                    assert odds/base <= (1+eps*t)**b+1e-10
                    checked+=1
    print("Window equality: all %d finite-star conditional odds and multilevel bounds pass."%checked)


if __name__=="__main__":
    tree_check()
    slab_check()
    finite_thermal()
    window_tie()
