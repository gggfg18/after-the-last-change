"""Finite simulation of an autonomous two-input memory. No external data."""
import numpy as np
from fractions import Fraction as F
rng=np.random.default_rng(190077)
tr=lambda a:np.linalg.svd(a,compute_uv=False).sum()
for d in range(2,8):
    for _ in range(6):
        u=np.linalg.qr(rng.normal(size=(2,d,d))+1j*rng.normal(size=(2,d,d)))[0]
        T=lambda x:np.mean((u@x)@u.transpose(0,2,1).conj(),axis=0)
        a,b=u[:,:,0]
        x=(np.outer(a,a.conj())-np.outer(b,b.conj()))/2
        sums=np.zeros(d)
        for k in range(95):
            sums+=np.array([tr(x[:i,:i])**2 for i in range(1,d+1)])
            x=T(x)
        assert np.max(sums-np.arange(1,d+1)**3)<1.e-10
print('36 pairs of unitaries, all cutoff ranks through dimension 7 passed')
# Absorb into one of two phases at the first negative input, then flip.
Tp=np.array([[1,0,0],[0,0,1],[0,1,0]],dtype=object)
Tm=np.array([[0,0,0],[1,0,1],[0,1,0]],dtype=object)
T=(Tp+Tm)*F(1,2);D=(Tp-Tm)*F(1,2)
sigma=np.array([F(1),F(0),F(0)])
s=F(0)
for i in range(20):
    y=D@sigma
    for _ in range(120):y=T@y
    assert abs(sum(abs(y))-F(2,3)*F(1,2)**i)<F(1,2**110)
    s+=F(2,3)*F(1,2)**i
    sigma=T@sigma
assert s==F(4,3)*(1-F(1,2**20))
print('three-state extremizer: exact rational distances through 20 questions')
for _ in range(8000):
    a1,a2=rng.uniform(size=2)
    th=rng.uniform(0,2*np.pi)
    O=np.array([[np.cos(th),-np.sin(th)],[np.sin(th),np.cos(th)]])
    w=rng.normal(size=(2,2));w=w/np.linalg.norm(w,axis=1)[:,None]*np.array([1-a1,1-a2])[:,None]
    a=.5*(a1+a2)
    h=np.linalg.solve(O-a*np.eye(2),np.mean(w,axis=0))
    gain=np.linalg.norm((w[0]-w[1])/2+(a1-a2)*h/2)/(1-a)
    assert gain<=4/3+1.e-9
print('8000 transient-to-recurrent rotations passed')
for N in [4,16,100,400,1600,6400,1000000]:
    theta=N**-.5;p=1/N; z=(1-p)*np.cos(theta)
    r=p*np.sin(theta)/(1-z)
    d=r*z**(N-1)
    total=r/(1-z)
    print('N, first, Nth, total, normalized Nth and total:',N,*[round(x,8) for x in (r,d,total,d*N**.5,total/N**.5)])
    if N>100000:
        assert abs(d*N**.5-2/3*np.exp(-1.5))<1.e-5 and abs(total/N**.5-4/9)<1.e-5
    if N>1000:continue
    # working cosine, working sine, latched plus/minus; column states
    co=np.cos(theta);si=np.sin(theta)
    def transfer(x):
        return np.array([[1-p,0,0,0,0],[0,(1-p)*co,-x*(1-p)*si,0,0],
                         [0,x*(1-p)*si,(1-p)*co,0,0],[p/2,x*p*si/2,p*co/2,1,0],
                         [p/2,-x*p*si/2,-p*co/2,0,1]])
    T=(transfer(1)+transfer(-1))/2;D=(transfer(1)-transfer(-1))/2
    sig=np.array([1.,1.,0.,0.,0.])
    for i in range(1,N+1):
        y=D@sig
        yy=np.linalg.matrix_power(T,100*N)@y
        assert abs(yy[3]-yy[4]-r*z**(i-1))<1.e-10
        sig=T@sig
for j in range(1,14):
    N=4**j;t=N**(-.5);z=(1-1/N)*np.cos(t)
    assert N*2**(-j)/N*np.sin(t)*z**(N-1)/(1-z)>.13
print("autonomous recording and infinitely many rate scales OK")
