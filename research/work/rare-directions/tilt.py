"""Direct checks of Z: compute stationary tilt and joint score distribution separately."""
import numpy as np
from scipy.linalg import solve
def test(seed):
    rng=np.random.default_rng(seed);d=3+seed%6
    pi=rng.uniform(.1,1,d);pi/=pi.sum()
    f=rng.uniform(0,1,(d,d))
    pos=np.triu(f,1)
    hidden=f+f.T
    np.fill_diagonal(hidden,0)
    pos[:,-1]=0
    C,R,L=[q/pi[:,None] for q in (pos,pos.T,hidden)]
    L-=np.diag(L.sum(axis=1))
    D=np.diag((C+R).sum(axis=1));H=D-L
    F=solve(H,C);B=solve(H,R)
    assert np.allclose((F+B).sum(axis=1),1)
    m=14
    hist=[np.ones(d)]
    for _ in range(m):
        a=np.zeros((len(hist)+1,d))
        for j,v in enumerate(hist):
            a[j]+=B@v;a[j+1]+=F@v
        hist=a
    scores=np.arange(-m,m+1,2)
    assert np.allclose(hist.sum(axis=0),1)
    for theta in (.05,.25,.75,1.5,2.1):
        c=np.cosh(theta)
        Q=L+(C*np.exp(-theta)+R*np.exp(theta))/c
        Q-=np.diag(Q.sum(axis=1))
        U=Q.T.copy();U[-1,:]=1
        q=solve(U,np.eye(d)[-1])
        assert (q>0).all() and np.allclose(q@Q,0)
        h=np.sqrt(q/pi)
        assert np.diff(np.sort(np.log(h))).max()<=theta+1e-10
        G=F*np.exp(theta)+B*np.exp(-theta)
        assert (G@h<=h*c+1e-10).all()
        mgf=np.exp(theta*scores)@hist
        assert np.allclose(mgf,np.linalg.matrix_power(G,m).sum(axis=1))
        assert np.all(mgf<=c**m*h/min(h)+1e-7)
    for k in scores[scores>0]:
        assert np.all(hist[scores>=k].sum(axis=0)<=np.exp(-max(0,k-d+1)**2/(2*m))+1e-10)
for j in range(60):test(j)
print('Z1-Z3: 60 reversible systems, 300 tilted chains, 420 threshold checks passed.')
