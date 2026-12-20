"""C. Finite checks of the identities used for an autonomous writing chain."""
import itertools
import math
import numpy as np
from scipy.interpolate import BSpline
from scipy.linalg import block_diag, expm
from scipy.special import roots_legendre, jv

pi=np.pi

def close(a,b,tol=2e-10):
    np.testing.assert_allclose(a,b,atol=tol,rtol=tol)

def quadrature(l,M):
    x,w=roots_legendre(128)
    y=(np.arange(l)[:,None]+(x+1)/2).reshape(-1)
    f=BSpline.basis_element(np.arange(l+1))(y)
    t=2*pi*y
    g=np.abs(sum(np.exp(1j*k*t) for k in range(M)))**2/M
    w=np.tile(w/2,l)*f*g
    close(w.sum(),1)
    return t,w

def poly(x,w,m):
    # Weighted Lanczos vectors, with positive off-diagonal recurrence.
    v=np.sqrt(w/w.sum())
    mat=[v]
    while len(mat)<m:
        y=x*mat[-1]
        for p in reversed(mat):
            y-=p.dot(y)*p
        mat.append(y/np.linalg.norm(y))
    return np.array(mat)

def K(P,x,t):
    return (P*np.exp(-1j*x*t))@P.T

M=4
for m in (1,2,3,4):
    L=2*m-1
    E,w=quadrature(L,M)
    P=poly(E,w,m+2)
    close(P@P.T,np.eye(m+2))
    H=(P*E)@P.T
    close(np.triu(H,2),0)
    assert min(np.diag(H,1))>0
    for n in range(10):
        k=K(P,E,n)
        close(k[0,0],max(0,1-n/M))
        if n>=M:
            close(k[:m,:m],0)
            assert abs(k[m-1,m])>1e-10
    # C6: weaker target. Starting at site zero, no write below m survives.
    E,w=quadrature(m,M)
    P=poly(E,w,m+1)
    for n in range(M,M+5):
        close(K(P,E,n)[:m,0],0)
    assert abs(K(P,E,M-1)[0,0])>.01
E,w=quadrature(1,1)
P=poly(E,w,22)
H=(P*E)@P.T
j=np.arange(1,22)
close(np.diag(H,1),pi*j/np.sqrt(4*j*j-1))
close(np.diag(H),pi)
close(abs(K(P,E,.5)[0,0])**2,4/pi**2)
# Uniform hopping chain has semicircle density, centered return J1(2at)/(at).
t,w=roots_legendre(150)
theta=pi*(1+t)/2
for n in np.arange(1,6):
    close((np.sin(theta)**2*w)@np.exp(2j*n*np.cos(theta)),jv(1,2*n)/n)
print("C1-C3/C6: 4 moment orders, 4 Jacobi blocks and semicircle control OK")

# Pair positive kernels explicitly and integrate the C4 jitter response.
v,wv=roots_legendre(92)
u,wu=roots_legendre(46)
for a in [.07,.125,.42]:
    y=np.r_[pi*(v-1),pi*(v+1)]
    p=np.tile(wv,2)*pi*np.sin(a*(2*pi-np.abs(y)))/(4*pi*pi*a*np.sinc(a)**2)
    close(p.sum(),1)
    assert np.all(p>=0)
    X=(y[:,None]+pi*u[None,:]+3*pi).ravel()
    W=(p[:,None]*(wu/2)[None,:]).ravel()
    W*=abs(sum(np.exp(1j*k*X) for k in range(M)))**2/M
    close(W.sum(),1)
    for n in (M-1,M,M+1,M+3):
        for b in (0,-a,a):
            R=W@np.exp(-1j*(n+b)*X)
            if n>=M:close(R,0)
            if n==M-1 and b==0:close(R,1/M)
print("C4: 3 hidden jitter pairs, 36 distinct gate delays OK")

# Program with a fixed source in {0,1} and blank symbol 2.
def gate(j,source,choice,m):
    words=list(itertools.product(range(3),repeat=m))
    result=np.zeros((3**m,3**m))
    for i,b in enumerate(words):
        prev=b[j-1] if j else source
        x=list(b)
        if prev!=2:
            wanted=prev^choice[j]
            if b[j]==2:x[j]=wanted
            if b[j]==wanted:x[j]=2
        result[words.index(tuple(x)),i]=1
    return result

m=2
N=6
h=H[:N,:N]
eye=np.eye(3**m)
for src,c0,c1 in itertools.product(range(2),repeat=3):
    choices=(c0,c1)
    gates=[gate(j,src,choices,m) if j<m else eye for j in range(N-1)]
    Ds=[eye]
    full=np.kron(np.diag(np.diag(h)),eye)
    for j,V in enumerate(gates):
        a=slice(9*j,9*j+9)
        b=slice(9*j+9,9*j+18)
        full[b,a]=h[j,j+1]*V
        full[a,b]=h[j,j+1]*V.T
        Ds.append(V@Ds[-1])
    D=block_diag(*Ds)
    close(full,D@np.kron(h,eye)@D.T)
    outword=(src^c0,src^c0^c1)
    index=3*outword[0]+outword[1]
    assert Ds[-1][index,-1]==1
    proj=np.outer(eye[index],eye[index])
    conserved=D@np.kron(np.eye(N),Ds[-1].T@proj@Ds[-1])@D.T
    close(conserved@full,full@conserved)
    for t0 in [.65,1.25]:
        msg=expm(-1j*t0*full)[:,8].reshape(N,-1)
        v=expm(-1j*t0*h)[:,0]
        close(msg,v[:,None]*np.stack([Q[:,-1] for Q in Ds]))
        close(np.linalg.norm(msg[:,index])**2,1-np.linalg.norm(v[:m])**2)
print("C5/C10: 8 logical inputs, 16 unwritten probabilities, conserved effects OK")

# Compute the projection norm in C8 at selected times, not a continuum test.
def evaluate(m):
    q=math.ceil(m**(1/3))
    j=np.arange(-q,q+1)
    theta=(np.arange(2048)+.5)*pi/2048
    x=np.cos(theta)
    A=np.cos(2*np.outer(theta-pi/2,j)).sum(axis=1)/np.sqrt(len(j))
    w=A*A/len(A)
    close(w.sum(),1)
    c=np.cos(np.outer(theta,np.arange(m)))
    U=np.linalg.qr(c*np.sqrt(w[:,None]),mode="reduced")[0]
    z=m+np.array([-3,4,8,15,30])*m**(1/3)
    norm=(abs((np.exp(-1j*z[:,None]*x)*np.sqrt(w))@U)**2).sum(axis=1)
    assert norm[0]>.995 and norm[-1]<.08
    print("C7/C8: m =",m,"sampled unfinished probabilities",np.round(norm,6))
for m in (20,80,240):evaluate(m)

# Projection onto low degree polynomials in a sum is bounded by convolution.
rng=np.random.default_rng(27)
X=[]
W=[]
for i in range(3):
    X.append(np.sort(rng.random(7)))
    w=rng.uniform(1,3,7)
    W.append(w/w.sum())
E=np.sum(np.stack(np.meshgrid(*X,indexing='ij')),axis=0).ravel()
w=np.prod(np.stack(np.meshgrid(*W,indexing='ij')),axis=0).ravel()
for t0 in (.6,2,5,7,13):
    d=np.array([1.])
    for x,p in zip(X,W):
        d=np.convolve(d,abs(K(poly(x,p,7),x,t0)[:,0])**2)
    actual=abs(K(poly(E,w,7),E,t0)[:,0])**2
    assert np.all(actual.cumsum()<=d[:7].cumsum()+1e-11)
print("C9: 35 low-degree convolution inequalities OK")

# Multiplication by energy-dependent two-port effects is shift invariant.
E,w=quadrature(3,M)
for n in (M,M+1,M+4):
    for k in (0,1,2):
        close((w*(E/(6*pi))**k)@np.exp(-1j*n*E),0)
    a=(w*(E/(6*pi))**3)@np.exp(-1j*n*E)
    assert abs(a)>1e-10
    for d0 in (1,2,3):
        vs=[np.stack([np.ones(len(E)),np.exp(-1j*b*E)],axis=1)/np.sqrt(2) for b in (n,n+d0)]
        mat=[v[:,:,None]*v.conj()[:,None,:] for v in vs]
        hel=.5+.25*w@np.abs(np.linalg.eigvalsh(mat[1]-mat[0])).sum(axis=1)
        close(hel,.5+.5*w@np.abs(np.sin(d0*E/2)))
print("C11: finite-band phase moments and 9 invariant Helstrom tests OK")
