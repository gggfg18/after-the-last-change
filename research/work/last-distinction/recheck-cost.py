"""Finite tests of the rank bound, protected directions, and the exact initial delay line."""
import numpy as np
from scipy.linalg import null_space
rng=np.random.default_rng(46611)
def unitary(n):
    x=rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return np.linalg.qr(x)[0]
def moments(N,p):
    m=int(np.ceil(np.sqrt(N*np.log2(N))))
    L=N+m+1
    w=int(np.ceil(L/m))
    r=int(np.ceil(4*np.log2(N)))
    k=int(np.ceil(L*(p+1/N)))
    x=np.arange(L)
    # FFT of the finite group probability measure
    a=np.fft.fft((x<k).astype(float))/L
    b=np.fft.fft((x<w).astype(float))/w
    tail=abs(b[m+1:N+1])
    assert tail.max()<.5
    # retain the symbolic bound on the tail; do not rely on cancellation in an inverse FFT
    eta=tail.max()**r*N/np.sqrt(k/L)
    cost=k+r*(w-1)+2*m+1
    assert 1-k/L+4*eta<=1-p
    assert abs((a*b**r)[m+1:N+1]).sum()<=eta+1e-12
    return cost, m, L
for n in [1024,16384,262144]:
    d,m,L=moments(n,.55)
    print('F6  N=%d cutoff=%d total upper bound %d d/N=%.7f'%(n,m,d,d/n))
def shift(N,m,w,r,k):
    L=N+m+1
    h=np.zeros(L);h[:k]=1.
    for _ in range(r):h=sum(np.roll(h,j) for j in range(w))/w
    t=np.arange(L)*2*np.pi/L
    z=(1-h)/L
    # direct elimination of affine dependencies until no more than 2m+1 remain
    z[z<1e-14]=0
    while np.count_nonzero(z)>2*m+1:
        i=np.flatnonzero(z)[:2*m+2]
        rmat=np.exp(1j*np.outer(np.arange(m+1),t[i]))
        b=null_space(np.vstack([rmat.real,rmat.imag[1:]]))[:,0]
        ratio=np.min(z[i][b>0]/b[b>0])
        z[i]-=ratio*b;z[z<1e-14]=0
    b=np.sqrt(np.r_[h/L,z])
    f=np.sqrt(np.r_[h/L,z*0]);f/=np.linalg.norm(f)
    u=np.exp(-1j*np.r_[t,t])
    i=b>0
    return u[i],b[i].astype(complex),f[i].astype(complex)
for _ in range(15):
    dim=12
    U=unitary(dim)
    R=U.copy();R[:3,:]=0
    x=np.diag([.2,.5,.3]+[0.]*(dim-3))
    S=x.copy()
    for j in range(29):x=R@x@R.conj().T;S=S+x
    assert np.linalg.eigvalsh(S)[-1]<=.5+1e-10
N=128;m=16
u,b,f=shift(N,m,10,5,56)
gamma=(u[None,:]**np.arange(1,N+1)[:,None])@abs(b)**2
assert abs(gamma[:m]).max()<1e-10
assert len(b)<=56+5*9+2*m+1
obj=(u[None,:]**np.arange(m+1,N+1)[:,None])@(b.conj()*f)
eta=np.sum(abs(obj))
p=abs(f.conj()@b)**2-4*eta
assert p>.25
print('F5-7 explicit d=%d, N=%d, p=%.8f, eta=%.8f'%(len(b),N,p,eta))
for M in [0,4,11]:
    D=len(b)+M
    v=np.zeros((D,D),complex);v[M:,M:]=np.diag(u)
    B=np.r_[np.zeros(M),b]
    if M:
        e=np.eye(D)[:M]
        v+=np.outer(e[0],B.conj())+e[1:].T@e[:-1]+np.outer(v@B,e[-1]-B.conj())
    assert np.linalg.norm(v.conj().T@v-np.eye(D))<1e-8
    for _ in range(4):
        joint=np.outer(B,[1.,0.])
        # go to interaction picture of the ideal reader
        for j in range(1,N+M+1):
            joint=v@joint
            if j<=M+m:assert np.linalg.norm(B.conj()@joint)<1e-8
            joint+=np.outer(B,(B.conj()@joint)@(unitary(2)-np.eye(2)))
            rho=joint.T@joint.conj()
            tv=np.linalg.eigvalsh(np.diag([1.,0.])-rho)[-1]
            assert tv<=1-p+(4*eta if M else 0)+1.e-8
    print('F12 coherent probes, exact initial delay',M)
def multi(N):
    m=int(np.ceil(np.sqrt(N)))
    limits=[N//2,N]
    weight=[.3,.6,.1]
    a=np.r_[0,np.cumsum(weight)]
    # Smooth angular indicators with a periodic compact-support polynomial bump
    # on the auxiliary fine grid. Only a finite numerical test is intended.
    freq=np.arange(-m,m+1)
    masses=[]; starts=[]
    for i,L in enumerate([N//2+m+1,N+m+1,2*m+1]):
        x=np.arange(L)/L
        v=np.zeros(L)
        for j in range(100):
            t=(j+.5)/50-1
            delta=t*.023
            v+=(1-t*t)**5*((((x-delta)%1)>=a[i])&(((x-delta)%1)<a[i+1]))
        v/=sum((1-((j+.5)/50-1)**2)**5 for j in range(100))
        masses.append(np.fft.fft(v)/L)
    low=sum(y[freq] for y in masses)
    return abs(low[freq!=0]).max()
assert multi(40000)<.001
print('F10 initial moments short-band numerical test passed')
