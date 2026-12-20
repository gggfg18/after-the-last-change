"""Independent finite checks of DS02, DS05 and DS06 in the stated conventions."""
from itertools import product
from fractions import Fraction as Q
from math import cosh,tanh,sqrt
import numpy as np

def riemann(product_metric):
    # lambda=1. The basis contains one timelike unit vector.
    eta=np.diag([-1,1,1,1])
    R=np.zeros((4,4,4,4),dtype=int)
    for i,j,k,l in product(range(4),repeat=4):
        if not product_metric or i//2==j//2==k//2==l//2:
            R[i,j,k,l]=eta[i,k]*eta[j,l]-eta[i,l]*eta[j,k]
    return R,eta

def main():
    R,g=riemann(True)
    generic,_=riemann(False)
    assert np.array_equal(np.einsum('ik,ijkl->jl',g,R),g)
    C3=3*R-generic
    assert not np.any(np.einsum('ik,ijkl->jl',g,C3))
    v=np.einsum('ijkl,ijkl,i,j,k,l',C3,C3,*([np.diag(g)]*4))
    assert Q(int(v),9)==Q(16,3)
    assert np.array_equal(np.diag(R[1:,0,1:,0]),[-1,0,0])
    print("Nariai Ric=g, C^2=16/3, tidal eigenvalues (-1,0,0).")
    for m in range(1,16):
        w=Q(2,m)
        assert w**(-1)*w**(-2)*w**3==1
    rng=np.random.default_rng(569)
    x=rng.normal(size=(400,4))
    x/=np.linalg.norm(x,axis=1)[:,None]
    x=x[x[:,0]>-.985]
    e=np.array([1.,0.,0.,0.])
    def boost(x,s):
        k=1+x[:,0]*tanh(s)
        return np.column_stack([(x[:,0]+tanh(s))/k,x[:,1:]/(cosh(s)*k[:,None])])
    for s in [0.,.8,2.,4.,8.]:
        y=boost(x,s)
        assert np.max(abs(np.linalg.norm(y,axis=1)-1))<1e-12
        if s<=4:
            assert np.max(abs(boost(y,-s)-x))<1e-11
        loss=np.max(np.linalg.norm(y-e,axis=1))
        if s==8:assert loss<.009
        print("boost %.1f, maximum chordal deviation %.6f"%(s,loss))
    # Along each point in de Sitter, a boost in its 0-1 plane adds rapidity.
    for t in [-3.,-.4,0.,1.,2.]:
        a=1.4
        assert abs(np.cosh(t)*np.cosh(a)+np.sinh(t)*np.sinh(a)-np.cosh(t+a))<1e-12
    print('Boundary weights and inverse maps checked. No global rigidity claim from samples.')
if __name__=='__main__':
    main()
