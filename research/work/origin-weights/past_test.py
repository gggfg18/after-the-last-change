"""Can a single stationary classical bit force a visible relational change? MW57–62."""
import numpy as np
from scipy.linalg import block_diag
I=np.eye(2)
X=np.array([[0.,1],[1.,0]])
Y=np.array([[0.,-1j],[1j,0]])
Z=np.diag([1.,-1.])
pauli=np.stack([X,Y,Z])
def adj(a):return a.conj().T
def check(a,b):np.testing.assert_allclose(a,b,atol=1e-11,rtol=1e-11)
def distance(a,b):return np.sum(abs(np.linalg.eigvalsh(a-b)))/2
def initial(d,beta):
    D=np.diag(np.linspace(1,-1,d))
    return (np.eye(2*d)+beta*np.kron(Z,D))/(2*d)
def check_triple(W,p,beta):
    d=len(W[0]);r=initial(d,beta)
    U=sum(np.sqrt(q)*w for q,w in zip(p,W))
    V=[adj(U)@w for w in W]
    C=[np.sqrt(q)*v for q,v in zip(p,V)]
    check(sum(C),np.eye(d));check(sum(adj(c)@c for c in C),np.eye(d))
    for i,c in enumerate(C):
        check(c@adj(c),p[i]*np.eye(d))
        for a in C[:i]:check(c@adj(a)+a@adj(c),0.)
    states=[np.kron(I,v)@r@np.kron(I,adj(v)) for v in V]
    for s in states:
        check(s[:d,:d]+s[d:,d:],np.eye(d)/d)
        check(s[:d,d:],0.)
    dist=np.array([distance(s,t) for i,s in enumerate(states) for t in states[:i]])
    assert dist.max()+1e-12 >= beta*(2/(d-1))/np.sqrt(3*d)
    return dist
axes=np.array([[1/np.sqrt(2),1/np.sqrt(6),1/np.sqrt(3)],[-1/np.sqrt(2),1/np.sqrt(6),1/np.sqrt(3)],[0,-2/np.sqrt(6),1/np.sqrt(3)]])
check(axes@axes.T,np.eye(3))
W=[I]+[1j*np.tensordot(w,pauli,axes=1) for w in axes[:2]]
for beta in [0.,1e-5,.12,.5,.84,1.]:
    for p in [[1/3]*3,[.01,.18,.81],[.7,.29,.01]]:
        dist=check_triple(W,p,beta)
        check(dist,beta*np.sqrt(2/3))
    print("fixed old bit beta=%.5f, three actual joint distances"%beta,np.round(dist,8))
rng=np.random.default_rng(668)
for d in range(2,20,2):
    for _ in range(8):
        u=np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))[0]
        check_triple([u@np.kron(w,np.eye(d//2))@adj(u) for w in W],rng.dirichlet(np.ones(3)),rng.uniform())
for beta in [.01,.63,.99]:
    r=initial(2,beta)
    Q=np.eye(4)[:,[0,3,1,2]]
    F=[Q@block_diag(x,x)@Q.T for x in [I,1j*X,1j*Y,1j*Z]]
    u=sum(F)/2
    cs=[adj(u)@x/2 for x in F]
    check(sum(cs),np.eye(4));check(sum(adj(c)@c for c in cs),np.eye(4))
    for i,c in enumerate(cs):
        check(c@r@adj(c),r/4)
        for a in cs[:i]:check(c@r@adj(a)+a@r@adj(c),0.)
print("72 rotated triples up to d=18; joint operations restore four invisible labels.")
