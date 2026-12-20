"""Check D1–D3 on finite horizons. No infinite claim inferred by sampling."""
import numpy as np
from math import factorial
from scipy.linalg import expm
def validate():
    # Star event chain
    for rate in (.01,.2,1,30):
        Q=rate*np.array([[-2,1,1],[1,-1,0],[1,0,-1]],float)
        P=np.eye(3)+Q/(-np.diag(Q)[:,None])
        assert np.allclose(P[0],[0,.5,.5]) and np.allclose(P[1:,0],1)
        assert np.max(abs(np.ones(3)@Q))==0
        assert abs(1/(1/(-Q[0,0])+1/(-Q[1,1]))-2*rate/3)<1e-13
    # Equal triangle. Orientation count distribution obtained by dynamic programming.
    v=np.zeros((3,1));v[0]=1.
    import math
    for n in range(1,121):
        u=np.zeros((3,n+1))
        u[:,1:]+=np.roll(v,1,axis=0)/2
        u[:,:-1]+=np.roll(v,-1,axis=0)/2
        assert np.max(abs(u.sum(axis=0)-np.array([math.comb(n,k)*2.**(-n) for k in range(n+1)])))<2e-15
        v=u
    # Tilted embedded jump reward and potential. Block matrix gives expected scores.
    rng=np.random.default_rng(1801)
    for m in range(2,7):
        for _ in range(18):
            E=np.sort(rng.uniform(-.5,1,m))
            h=rng.uniform(0,1,(m,m));h=h+h.T+np.maximum.outer(E,E)
            H=np.zeros(m)
            for beta in sorted(rng.uniform(.01,5,30),reverse=True):
                nu=rng.uniform(.5,1,(m,m));nu=nu+nu.T
                Q=nu*np.exp(-beta*(h-E[:,None]));Q-=np.diag(Q.sum(axis=1))
                f=rng.uniform(-.5,.5,(m,m));f=f-f.T
                score=(Q*f).sum(axis=1)
                T=rng.uniform(.1,3)
                W=np.zeros((m+1,m+1));W[:m,:m]=Q;W[:m,m]=score
                R=expm(W*T)
                H=R[:m]@np.r_[H,1]
                assert max(abs(H))<=2*(factorial(m)-1)
                # Compare the unweighted transition matrix.
                if m==3 and _==0:
                    assert np.allclose(expm(Q*T),R[:m,:m])
    print('Star exit laws, 120 exact binomial comparisons, 2700 conditional score potentials checked.')
if __name__=='__main__':validate()
