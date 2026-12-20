"""Finite identities and quadratures for arrow.md, not infinite-dimensional proofs."""
import numpy as np
from scipy.special import roots_legendre
from scipy.linalg import expm
pi=np.pi
rng=np.random.default_rng(1487)

def close(x,y,tol=3e-10):
    np.testing.assert_allclose(x,y,rtol=tol,atol=tol)

def random_matrix(n):
    return rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))

def residues(a,b):
    # Positive square roots of the negative conventional residues at a_j.
    r=np.array([np.prod(b-ai)/np.prod(np.delete(a-ai,i)) for i,ai in enumerate(a)])
    assert np.all(r>0)
    return np.sqrt(r)

# A4. This verifies the regularised commutator identity algebraically.
# It does not posit a nontrivial monotone orbit in a finite matrix space.
for n in [3,7,14]:
    B=random_matrix(n)
    H=B@B.conj().T
    B=random_matrix(n)
    A=(B+B.conj().T)/2
    for delta in (.01,.2,2):
        R=np.linalg.inv(np.eye(n)+delta*H)
        X=H@R
        close(X@A-A@X,R@(H@A-A@H)@R)

# A5-A8. Finite stages of the positive-measure nowhere-dense example.
parts=[(0.,1.)]
for j in range(1,7):
    parts=[z for a,b in parts for z in [(a,(a+b-4**(-j))/2),((a+b+4**(-j))/2,b)]]
    a,b=np.array(parts).T
    v=residues(a,b)
    D=np.outer(v,v)
    S=np.diag(a)
    close(v@v,.5+2.**(-j-1))
    close(np.linalg.eigvalsh(S+D),b)
    for x in (b[:-1]+a[1:])/2:
        g=1+(v*v)@(1/(a-x))
        assert g>0
        close(g,np.exp(np.log(abs(b-x)).sum()-np.log(abs(a-x)).sum()))
    for u in np.linspace(0,1,9):
        d=np.linalg.eigvalsh(S+u*D)
        assert np.all(d>=a-1e-12) and np.all(d<=b+1e-12)
print("A4-A8: 9 resolvent identities and 6 interval stages up to rank 64 passed")

# A9-A10. Simultaneous saturation, including the outer projection.
def twoband(a):
    left=np.array([0.,1-a])
    v=residues(left,np.array([a,1.]))
    S=np.diag(left)
    D=np.outer(v,v)
    h=v/np.sqrt(2*a)
    close(h*h,np.array([1,1-2*a])/(2*(1-a)))
    close(h@S@h,(1-2*a)/2)
    close(h@D@h,2*a)
    return S,D,h
for a in (.001,.05,.18,.35,.49,.49999):
    S,D,h=twoband(a)
    ell=2*a*(1-a)
    close(1-np.sqrt(1-2*ell),2*a)
    leaks=[]
    for t in np.linspace(0.,1.,61):
        A=S+t*D
        ev,U=np.linalg.eigh(A)
        root=(U*np.sqrt(np.maximum(0.,ev*(1-ev))))@U.T
        P=np.block([[A,root],[root,np.eye(2)-A]])
        close(P@P,P)
        K=P[2:,:2]
        close(K.T@K,A-A@A)
        v=2*np.linalg.norm(K,2)**2
        assert v<ell+1e-12
        leaks.append(v)
    close(max(leaks),ell)
close(.98-.5*.98**2,.4998)

# Independent time and frequency quadratures on the symmetric window.
x,w=roots_legendre(86)
y,j=roots_legendre(131)
for bt in [.5,1.7,3.2627,6.2209,8.7871]:
    c=bt/2
    G=c/pi*np.sinc(c*(x[:,None]-x[None,:])/pi)*np.sqrt(np.outer(w,w))
    vals,vecs=np.linalg.eigh(G)
    lam=vals[-1]
    h0=vecs[:,-1]
    close(abs(h0@h0[::-1]),1.)
    wave=np.exp(1j*c*np.outer(y,x))@(np.sqrt(w)*h0)/np.sqrt(2*pi)
    mass=c*j@abs(wave)**2
    close(mass,lam)
    close(abs(wave),abs(wave[::-1]))
    for a in (.01,.3,.48):
        S,D,h=twoband(a)
        f0=(1-mass)/2
        p0=h@(S+f0*D)@h
        p1=h@(S+(1-f0)*D)@h
        ell=2*a*(1-a)
        close(p0,1-p1)
        close(p0,.5*(1-(1-np.sqrt(1-2*ell))*lam))
    print("A9-A10: B*tau = %.4f, optimal concentration = %.8f"%(bt,lam))

# A11. Negative-output half-line uses E=-n*u/(1-u).
s,v=(x+1)/2,w/2
f=np.exp(-1/(s*(1-s)))
f=f/np.sqrt(v@(f*f))
u,weights=(y+1)/2,j/2
t=np.linspace(-48,48,97)
waves=(v*f)*np.exp(-1j*np.outer(t,s))
ref=abs(waves.sum(axis=1))
for n in (1,3,10,100):
    translated=(v*f)*np.exp(-1j*np.outer(t,n+s))
    close(abs(translated.sum(axis=1)),ref)
    kernel=1/(n+np.outer(1-u,s))
    loss=n/(2*pi**2)*(abs(waves@kernel.T)**2)@weights
    bound=(v@f)**2/(2*pi**2*n)
    assert np.all(loss<bound)
    print("A11: n = %3d, sampled max = %.8f, bound = %.8f"%(n,max(loss),bound))

# A12. Orthogonal projections and effects with an excluded middle band.
count=0
for n in (2,5,12):
    for k in range(1,n):
        B=random_matrix(n)
        H=(B+B.conj().T)/(2*n)
        P=np.diag(np.arange(n)<k).astype(float)
        for t in (.01,.25,1.6,5.):
            U=expm(-1j*t*H)
            R=U.conj().T@P@U
            spec=np.linalg.eigvalsh(R-P)
            close(spec[-1],-spec[0])
            close(spec[-1],np.linalg.norm((np.eye(n)-P)@R,2))
            close(-spec[0],np.linalg.norm((np.eye(n)-R)@P,2))
            if spec[-1]<.98:
                Q=R[:,:k]@np.linalg.inv(R[:k,:k])@R[:k,:]
                close(Q,R)
            for a in (.02,.31):
                A=(1-a)*P+a*np.diag(rng.random(n))
                e=np.linalg.eigvalsh(U.conj().T@A@U-A)
                assert abs(e[0]+e[-1])<=2*a+1e-12
            count+=1
print("A12: %d projection pairs, reciprocal gains and split-band checks passed"%count)
