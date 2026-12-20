"""Finite checks for history-input.md. Python 3, NumPy and SciPy, no external files."""
from math import pi, sqrt, asin, cos, sinh, tanh
import numpy as np
from scipy.optimize import brentq

rng=np.random.default_rng(226)
def close(x,y,tol=3e-10):
    np.testing.assert_allclose(x,y,atol=tol,rtol=tol)
def vec(n):
    return rng.normal(size=n)+1j*rng.normal(size=n)
def proj(x):
    return np.outer(x,x.conj())
def unit(x):
    return x/np.linalg.norm(x)
def unitary(n):
    return np.linalg.qr(np.column_stack([vec(n) for _ in range(n)]))[0]
def tdist(X,Y):
    return np.linalg.svd(X-Y,compute_uv=False).sum()/2

# B1-B3. A hidden direction v has zero amplitude at the early event.
for _ in range(50):
    n=11
    a,b=np.eye(n)[:3],np.eye(n)[3:7]
    v=unit(np.r_[np.zeros(3),vec(n-3)])
    u=vec(n)
    u-=v*(np.vdot(b@v,b@u)/np.vdot(b@v,b@v))
    v*=np.linalg.norm(b@u)/np.linalg.norm(b@v)*1j*np.exp(-1j*np.angle(np.vdot(u,v)))
    x,y=unit(u+v),unit(u-v)
    c=np.vdot(v,u)/np.vdot(v,v)
    U=np.eye(n)+((c-1)/(c+1)-1)*proj(unit(v))
    Q=np.linalg.qr(np.column_stack([x,y,vec(n)]))[0]
    H=np.eye(n)-Q@Q.conj().T
    close(a@U,a);close(H@U,U@H)
    close(U@x,y);close(a@x,a@y)
    close(np.linalg.norm(b@x),np.linalg.norm(b@y));close(np.vdot(b@x,b@y),0)
    close(H@x,0);close(H@y,0)
T=np.roll(np.eye(4),1,axis=0)
H=np.kron(2*np.eye(4)-T-T.T,np.eye(2))
c,s=(np.eye(4)[i]-np.eye(4)[i+2] for i in [0,1])
ring=np.array([(np.kron(c,[1,0])+np.kron(s,[1,z])/sqrt(2))/2 for z in [1,-1]])
close(H@ring.T,2*ring.T);close(ring[0,:2],ring[1,:2]);close(ring[0,2:4]@ring[1,2:4],0)
close((ring.reshape(2,4,2)**2).sum(-1),.25)
# B3-B4. Laplacian with arbitrary unitary propagation, all eigenvalue sectors.
for n in (3,6,11):
    D=np.diff(np.eye(n),axis=0);g=np.arange(n)
    W=[unitary(3) for _ in range(n)]
    Lap=D.T@D
    for k in range(n):
        psi=unit(np.cos(pi*k*(g+.5)/n))
        close(Lap@psi,4*np.sin(pi*k/(2*n))**2*psi)
        A=psi[0]*W[0];B=psi[-1]*W[-1]
        assert abs(psi[0])>0
        close(B@np.linalg.pinv(A)@A,B)
        X,Y=proj(unit(vec(3))),proj(unit(vec(3)))
        close(tdist(A@X@A.conj().T,A@Y@A.conj().T),tdist(B@X@B.conj().T,B@Y@B.conj().T))
print("B1-B4: fixed-energy phase gates, four-site ring and open chains passed.")

# B5-B6. Simultaneous attainability on nonuniform clocks with a nonmonotone score.
for m in (2,3,4,6):
    p=rng.dirichlet(np.ones(12))
    for r in (m,m*m):
        q=rng.uniform(1/r,1,12);q[0]=1/r;q[-1]=1.
        y=np.sqrt(p[:,None]*np.c_[q,1-q])
        angle_cost=np.linalg.norm(np.diff(y,axis=0))**2
        if r==m:
            M=y[:,0,None,None]*np.eye(m)+y[:,1,None,None]*(np.ones((m,m))-np.eye(m))/sqrt(m-1)
            for j,z in enumerate(M):
                close(np.diag(z@z.T),p[j])
                for v in z.T:assert np.linalg.eigvalsh(y[j,0]*z-proj(v)).min()>-1e-10
            cost=np.linalg.norm(np.diff(M,axis=0))**2/m
        else:
            W=np.stack([np.roll(np.eye(m),i,axis=0)@np.diag(np.exp(2j*pi*j*np.arange(m)/m))
                        for i in range(m) for j in range(m)])
            close(W.reshape(r,-1)@W.reshape(r,-1).conj().T,m*np.eye(r))
            coef=np.column_stack((y[:,0],np.tile(y[:,1,None]/sqrt(r-1),(1,r-1))))
            K=coef[:,:,None,None]*W[None,:,:,:]
            flat=K.reshape(-1,m);close(flat.conj().T@flat,np.eye(m))
            close((coef**2).max(axis=1),p*q)
            cost=np.linalg.norm(np.diff(K,axis=0))**2/m
        close(cost,angle_cost)
# B7. Compare the formula to the smallest eigenvalue under fixed boundary directions.
for L in (1,2,5,14):
    for alpha in (.1,.4,1.1,1.4):
        k=brentq(lambda v:cos((L+.5)*v)-cos(v/2)*cos(alpha),0,pi/(2*L+1))
        R=np.zeros((2*L+2,2*L));R[0,0]=1;R[-2:,-1]=[cos(alpha),np.sin(alpha)]
        R[2:-2,1:-1]=np.eye(2*L-2)
        D=np.kron(np.diff(np.eye(L+1),axis=0),np.eye(2))@R
        close(np.linalg.eigvalsh(D.T@D)[0],2*(1-cos(k)))
# B2a. The optimal trace norm constant and uniform-probability saturation.
for n in (2,3,7,11,29):
    edge=np.diff(np.eye(n),axis=0);H=edge.T@edge/2
    K=np.sign(np.subtract.outer(np.arange(n),np.arange(n))).T
    close(H@K-K@H,np.diag([1]+[0]*(n-2)+[-1]))
    c=1/np.tan(pi/(2*n))
    close(np.linalg.norm(K,ord=2),c)
    z=unit(np.exp(1j*pi*np.arange(n)/n))
    F=proj(z)-proj(z.conj())
    vals,U=np.linalg.eigh(H)
    R=U.T@(1j*F)@U
    d=np.subtract.outer(vals,vals)
    T=U@(np.divide(R,d,out=np.zeros_like(R),where=d!=0))@U.T
    close(H@T-T@H,1j*F)
    close(abs(T[0,0]-T[-1,-1]),2*c)
    T-=T[0,0]*np.eye(n)
    Z=np.diag([1.,-1.])
    rho=np.eye(2*n)/(2*n)+np.kron(T,Z)/(4*n*np.linalg.norm(T))
    assert np.min(np.linalg.eigvalsh(rho))>0
    close(np.diag(rho).reshape(n,2).sum(1),1/n)
    joint=np.kron(H,np.eye(2))
    close(tdist(rho[:2,:2],rho[-2:,-2:]),c*tdist(joint@rho,rho@joint))
print("B5-B7: 8 simultaneous score profiles and 16 boundary spectra passed.")

# B8-B10. Classical ambiguity, common unconditioned state, remote screening.
for m in (2,4):
    for q in (1/m,.7,1):
        p=1/(m*q)
        for x in range(m):
            v=np.full(m,(1-q)/(m-1));v[x]=q
            assert np.all(p*v<=1/m+1e-12)
            close(np.max(p*v)*m,1)
    bell=unit(np.eye(m).ravel())
    for q in (m**-2,.7,1):
        p=1/(m*m*q)
        tau=p*(q*proj(bell)+(1-q)*(np.eye(m*m)-proj(bell))/(m*m-1))
        effect=(tau*m*m).T
        close(np.linalg.eigvalsh(effect)[-1],1.)
        assert np.linalg.eigvalsh(effect)[0]>=-1e-12
        close(effect.T/m**2,tau)
        close(np.trace(tau),p);close(np.trace(tau@proj(bell)),1/m**2)
print("B8-B10: classical and quantum screening at the threshold passed.")

# B11. Independent eigenvalue formula for the Neumann and Dirichlet ends.
def boundary(n,d):
    t=pi*np.arange(n)/n
    wN=2*np.cos(t/2)**2/n;wN[0]*=.5
    v=pi*(2*np.arange(n-1)+1)/(2*n-1)
    wD=4*np.cos(v/2)**2/(2*n-1)
    lam=4*np.sin(np.r_[t,v]/2)**2
    w=np.r_[d*wN,(1-d)*wD]
    close(np.sum(w),1.)
    def f(z):
        u=1/(lam+z)
        return np.sum(u*w)**2/np.sum(u*u*w)-d
    z=brentq(f,1e-18,10.,xtol=1e-21)
    S=d/np.sum(w/(lam+z))-z
    if n<50:
        A=np.diff(np.eye(n),axis=0)
        B=A.T@A
        r=np.eye(n)[-1]
        u=np.linalg.solve(B+z*np.eye(n),r)
        v=np.r_[0.,np.linalg.solve(B[1:,1:]+z*np.eye(n-1),r[1:])]
        y=unit(np.c_[d*u+(1-d)*v,sqrt(d*(1-d))*(u-v)])
        close(y[-1,0]**2,d)
        close(np.sum(np.diff(y,axis=0)**2),S)
        assert np.min(y)>-1e-10
        assert np.min(y[:,0]**2-d*(y**2).sum(axis=1))>-1e-10
    return S
for n in (2,3,8,31):
    for d in (.5,.25,1/9,.03,1e-5):
        S=boundary(n,d)
        assert S>0
        assert S<=d/min(n-1,int(1/d))+1e-9
# B12-B13. Numerical convergence in three regimes, not proofs of the limits.
for d in (.5,.25,.1):
    close(boundary(2000,d),(1-sqrt(1-d))**2)
for n in (3,8,20):
    d=1e-7
    close(boundary(n,d)*(n-1)/d,(1-1/sqrt(n))**2,5e-7)
for t in (1,2,3,4,6,10):
    if t<=3: limit=t
    else:
        k=brentq(lambda k:t/(2*k)*(1/tanh(k)-k/sinh(k)**2)-1,.01,20)
        limit=t*k/tanh(k)-k*k
    xs=[n*n*boundary(n,t/n) for n in (1000,10000,100000)]
    assert abs(xs[-1]/limit-1)<.01
    print("B13: n*d =",t,"n^2 S ="," ".join("%.6f"%x for x in xs),"limit %.6f"%limit)
print("B11-B13: finite resolvents and three scaling regimes passed.")
