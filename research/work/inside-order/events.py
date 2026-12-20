"""Reproducible finite checks for D1-D15. No undecidability or limit is inferred from sampling."""
from itertools import product
from math import pi, cos, sin
from fractions import Fraction as F
import numpy as np
from scipy.linalg import solve_continuous_lyapunov, expm
from scipy.special import jv

def near(a,b,tol=2e-10):
    np.testing.assert_allclose(a,b,atol=tol,rtol=tol)

# D1-D3. Three excited levels and one decoupled dark state.
h=np.array([[0,1,0],[1,0,2],[0,2,3]],complex)
l1=np.zeros((4,3));l1[0,0]=.5;l1[3,2]=1
l2=np.zeros((4,3));l2[2,2]=1;l2[3,0]=.4
g=-1j*h-.5*(l1.T@l1+l2.T@l2)
assert np.max(np.real(np.linalg.eigvals(g)))<0
rho=np.eye(3)/3
s=0.
for _ in range(90):
    x=solve_continuous_lyapunov(g,-rho)
    y=l1@x@l1.T+l2@x@l2.T
    near(np.trace(y),np.trace(rho))
    s+=y[3,3].real
    rho=y[:3,:3]
near(s,1)
print("D1-D3: embedded jump channel and termination normalization OK")

# D4. Finite word witness via the reachable symmetric square in classical examples.
def witness(B,D,p):
    Q=[p];n=0
    vec=[];q=[]
    while Q:
        for x in Q:
            for b,d in zip(B,D):
                if (d@x)*sum(b@x)>0: return n+1
        for x in Q:
            z=np.kron(x,x)
            if np.linalg.matrix_rank(np.array(vec+[z]))>len(vec):
                vec.append(z)
                q.extend(b@x for b in B)
        Q,q=q,[]; n+=1
    return None

for k in range(1,9):
    r=np.eye(k)
    B=np.diag(np.ones(k-1),-1);B[-1,-1]=.5
    assert witness([B],[.5*r[-1]],r[0])==k
    B[-1,-1]=0
    assert witness([B],[r[-1]],r[0]) is None
print("D4-D5: first conflicts at depths 1-8 and unambiguous chains OK")

# D6-D7. Check all conditional labels and the aggregate matrix, not just one input.
for k in range(1,9):
    basis=np.eye(k+1)
    alpha=np.array([(basis[0]/np.sqrt(k)+(-1)**t*basis[j+1])/np.sqrt(2)
                   for j in range(k) for t in [0,1]])
    near(alpha.T@alpha,np.eye(k+1))
    V=np.array(list(product([0,1],repeat=k)))
    psi=np.column_stack((np.ones(2**k),(-1.)**V/np.sqrt(k)))/np.sqrt(2)
    probs=(psi@alpha.T)**2
    targets=np.stack((1-V,V),axis=-1).reshape(2**k,2*k)
    near(probs,targets/k)
    near(probs.sum(axis=1)/4,.25)
    assert len(np.unique(targets,axis=0))==2**k
    for j in range(k):
        sign=np.ones(k+1);sign[j+1]=-1
        near(psi*sign,psi[np.arange(2**k)^(1<<(k-1-j))])
print("D6-D7: 510 encoded words and orthogonality witnesses OK")

# D8. Verify all maximum products up to 30, check signature cardinality up to 16.
best=[1]
for b in range(1,31):
    best.append(max(j*best[b-j] for j in range(1,b+1)))
    if b==1:continue
    twos=(2*b)%3
    q=[2]*twos+[3]*((b-2*twos)//3)
    assert np.prod(q)==best[b] and sum(q)==b
    if b<=16:
        signatures={tuple(int(x==u) for x,m in zip(v,q) for u in range(m))
                    for v in product(*(range(m) for m in q))}
        assert len(signatures)==best[b]
print("D8: exact classical maximum for b=1..9",best[1:10])

# D9. A zero product of length two. Positivity, resets and continuation tested exactly.
I=np.eye(3,dtype=object)
A=[np.diag(np.array([1,1,0],dtype=object)),np.diag(np.array([0,0,1],dtype=object))]+[I]*4
c=F(1,4*(1+sum(np.sum(a*a) for a in A)))
K=[c*a for a in A]
Z=F(1,4)*I-sum(x.T@x for x in K)
rho=I*F(1,3)
Y=[x@rho@x.T for x in K]
Y.append(np.trace(Z@rho)*rho)
assert sum(np.trace(y) for y in Y)==F(1,4)
assert all(0<np.trace(y)<F(1,12) for y in Y[:6])
assert np.trace(K[1]@Y[0]@K[1].T)==0
assert np.trace(K[1]@Y[-1]@K[1].T)>0
# D10. Test exact translation of the cutpoint including equality; matrices here are illustrative.
for m in range(701):
    f=F(m,700)
    p=F(9,10)+(f-F(1,7))/10
    r=F(3,2)-p
    assert (p>F(9,10))==(m>100) and (p>=F(9,10))==(m>=100)
    assert 0<r<F(9,10) and p<1 and (6*F(3,4)+p+r)/8==F(3,4)
print("D9-D10: rational certificate, reset and strict/weak cutpoint checks OK")

# D11-D12. Compare the half-line amplitudes against a long truncated chain.
n=160;G=2*np.eye(n)-np.eye(n,k=1)-np.eye(n,k=-1)
for t in [1,4,10,25]:
    j=np.arange(n)
    amp=np.exp(-2j*t)*(1j**j)*(j+1)*jv(j+1,2*t)/t
    near(expm(-1j*t*G)[:,0],amp)
    near(np.vdot(amp,amp),1)
for t in [5,10,20,40,80,160]:
    n0=np.arange(6)
    a=(n0+1)*jv(n0+1,2*t)/t
    assert sum(a*a)*t**3 < 100
print("D11-D12: finite nearest-layer evolution, Bessel amplitudes and short-level decay OK")

# D13-D15. Continuous spectrum plus one atom, Cantor transform and sphere-distance bound.
for b in [.1,.5,.9]:
    assert 1-b*b>1-b
c=np.prod([abs(cos(2*pi/3**j)) for j in range(1,38)])
assert .371<c<.372
for n0 in range(8):
    t=2*pi*3**n0
    prod=np.prod([abs(cos(t/3**j)) for j in range(1,45)])
    near(prod,c)
times=np.geomspace(pi/2,2e6,2000)
vals=np.abs(np.prod(np.cos(times[:,None]/(3.**np.arange(1,45))),axis=1))
assert np.max(vals)<=np.sqrt(3)/2+1e-12
p=1-c*c
bound=c*c*p*p+(np.sqrt((1-c*c)/4+c*c*p*(1-p))-np.sqrt(1-c*c)/2)**2
assert 0<c*c*p*p<bound<=1
print("D13-D15: Cantor |phi(2pi)| = %.10f, bound at p=1-c^2 = %.10f"%(c,bound))

# D16-D17. On a large uniform grid build a sharp binary test and subtract the exact blank space.
for h in (0.,.3,.75,1.):
    n=64
    x=np.arange(n)/n
    u=np.array([1.,0.])
    v=np.array([h,np.sqrt(1-h*h)])
    psi=np.stack((np.tile(u,n),np.kron(np.exp(2j*pi*x),v)),axis=1)/np.sqrt(n)
    near(psi.conj().T@psi,np.eye(2))
    _,D=np.linalg.eigh(np.outer(u,u)-np.outer(v,v))
    P=np.kron(np.eye(n),np.outer(D[:,1],D[:,1]))
    R=[P,np.eye(2*n)-P];A=[]
    for r in R:
        z=r@psi
        p=r-z@np.linalg.pinv(z,rcond=1e-9)
        near(p@psi,0)
        near(p@p,p)
        A.append(p)
    near(A[0]@A[1],0)
    # Exact orthogonality at an integer Fourier mode away from the initial two.
    phi=np.repeat(np.exp(-2j*pi*11*x),2)[:,None]*psi
    for p,r in zip(A,R):near(p@phi,r@phi)
    success=.5*sum(np.linalg.norm(p@phi[:,i])**2 for i,p in enumerate(A))
    near(success,.5*(1+np.sqrt(1-h*h)))
print("D16-D17: common blank subspace, orthogonal joint readout, four binary spectra OK")
