"""F1-F8. Small-matrix checks; the quantifiers are proved in the accompanying text."""
from functools import reduce
from itertools import combinations
import numpy as np

def kron(*a):
    return reduce(np.kron,a)

I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1.,-1.]).astype(complex)
P=[X,Y,Z]
rng=np.random.default_rng(913)
tol=2e-10

def norm2(a):
    return float(np.vdot(a,a).real)

def partial(a,dims,j):
    m=int(np.prod(dims))//dims[j]
    return np.trace(a.reshape(*(dims+dims)),axis1=j,axis2=j+len(dims)).reshape(m,m)

def drop(a,dims):
    return sum(norm2(partial(a,dims,j)) for j in range(len(dims)))

def spectral(a):
    E,V=np.linalg.eigh(a)
    def F(f):
        return (V*f(E))@V.conj().T
    return E,V,F

def evolve(F,r,t):
    U=F(lambda E:np.exp(-1j*t*E))
    return U@r@U.conj().T

def ket(i,D):
    return np.eye(D,dtype=complex)[:,i]

def state(x):
    v=x/np.linalg.norm(x)
    return np.outer(v,v.conj())

# F2. Pure two-branch state. The trace norm of the visible difference vanishes.
for n in [3,4,5]:
    d=2**n
    H=sum(kron(*(I if i!=j else Z for j in range(n))) for i in range(n))
    E,V,F=spectral(H)
    r=state(ket(0,d)+ket(d-1,d))
    A=kron(*([X]*n))
    for t in [.102,1.,2.1]:
        rt=evolve(F,r,t)
        assert drop(rt-r,[2]*n)<tol and norm2(rt-r)>1e-4
        assert abs(np.trace(A@rt)-np.cos(2*n*t))<tol
E,V,F=spectral(kron(X,I)+kron(I,Z))
v=(ket(0,4)+ket(3,4))/np.sqrt(2)
r=state(v)
assert len(set(np.round(E[abs(V.conj().T@v)>1.e-8],8)))==3
assert drop(evolve(F,r,.73)-r,[2]*2)<tol
print('F2: n=3,4,5 phase factors and two-site exception passed.')

# F3-F4. The connected chain: full-rank reduced state of site 2 for each eigenket.
H=10*kron(Z,I,I)+kron(Z,X,I)+kron(I,X,X)+2*kron(I,Y,Y)+4*kron(I,Z,Z)
A=kron(X,Z,Z)
B=kron(Y,Z,Z)
E,V,F=spectral(H)
exact=sorted(10*z+s+u*np.sqrt(1+(4-2*s)**2) for s in [-1,1] for z in [-1,1] for u in [-1,1])
assert max(abs(E-exact))<tol and np.min(np.diff(E))>.1
assert np.sum(abs(E[:,None]-E[None,:]-20)<tol)==4
m=min(np.linalg.eigvalsh(partial(partial(state(v),[2]*3,2),[2,2],0))[0] for v in V.T)
assert m>.2
assert norm2(H@A-A@H-20j*B)<tol and norm2(H@B-B@H+20j*A)<tol
for beta in [0.,.07,.28]:
    g=F(lambda x:np.exp(-beta*x))
    g=g/np.trace(g)
    eps=np.linalg.eigvalsh(g).min()/2
    for t in np.linspace(0,1,20):
        rt=evolve(F,g+eps*A,t)
        assert np.linalg.eigvalsh(rt).min()>0
        change=(rt-g)/eps
        assert np.linalg.norm(change-A*np.cos(20*t)-B*np.sin(20*t))<1e-8
        assert drop(change,[2]*3)<tol
        assert np.linalg.norm(np.diag(V.conj().T@change@V))<1e-8
print('F3-F4: all 8 eigenvectors entangled on sites 2-3. 4 coincident gaps; 60 Gibbs checks.')

# F8. Compare the two explicitly projected measurement schemes on sites 1-2.
P0=kron(Z,Y,I)
Cops=(kron(Y,Y,I),kron(X,Y,I))
K=lambda C:(P0@C+C@P0)/2
def response(C):
    return np.array([np.trace(K(C)@L0) for L0 in (A,B)])
assert np.allclose([response(1j*(H@C-C@H)) for C in Cops],np.diag([-64,64]))
Id=np.eye(8)
for h in [1/4096,1/1024,1/256]:
    U=F(lambda E:np.exp(-1j*h*E))
    M=np.array([response(U.conj().T@C@U) for C in Cops])
    assert np.linalg.svd(M,compute_uv=False)[-1]>=64*h-32*18**2*h*h
    for t in [0,.019,.11,.43]:
        r=evolve(F,g+eps*A,t)
        def corr(st,C):
            s=0j
            for p in [-1,1]:
                L0=(Id+p*P0)/2
                w=U@L0@st@L0@U.conj().T
                for q in [-1,1]:
                    s+=p*q*np.trace(w@(Id+q*C)/2)
            return s
        values=np.array([corr(r,C)-corr(g,C) for C in Cops])/eps
        assert np.max(abs(np.linalg.solve(M,values)-[np.cos(20*t),np.sin(20*t)]))<1e-7
print('F8: sequential 1-2-site phase recovery passed for 12 time pairs.')

# F5-F6. Random even interactions. With and without one-body fields, test
# the frequency lower bound directly. The energy gaps need not be simple.
tests=0
for n in (2,3,4):
    dims=[2]*n
    D=2**n
    for q in range(4):
        He=np.zeros((D,D),complex)
        for i,j in combinations(range(n),2):
            for a in P:
                for b in P:
                    He+=rng.normal()*kron(*(a if l==i else b if l==j else I for l in range(n)))
        Ho=.03*sum(rng.normal()*kron(*(a if l==i else I for l in range(n))) for a in P for i in range(n))
        for add in (0,1):
            E,V,F=spectral(He+add*Ho)
            b=np.ptp(np.linalg.eigvalsh(add*Ho))
            for i,j in combinations(range(D),2):
                w=E[j]-E[i]
                if w<1e-8: continue
                R=np.outer(V[:,i],V[:,j].conj())
                assert drop(R,dims)+tol>=max(0,1-b/w)
                tests+=1
        E,V,F=spectral(He)
        for h in (.037,.45,2.,11.1):
            W=rng.normal(size=(D,D))+1j*rng.normal(size=(D,D))
            r=W@W.conj().T
            r/=np.trace(r)
            rdiag=V.conj().T@r@V
            a=norm2(np.where(abs(E[:,None]-E[None,:])>1e-8,rdiag,0))
            rm,rp=evolve(F,r,-h),evolve(F,r,h)
            d2=norm2(rp-rm)
            Bnd=4*a*(1-np.sqrt(max(0.,1-d2/(4*a))))**2
            assert drop(rm-r,dims)+drop(rp-r,dims)+tol>=Bnd>=d2**2/(16*a)-tol
print('F5-F6: frequency bound on',tests,'nonzero energy-pair operators; 48 three-date tests.')

# F7. Saturate the three-date curve and average, check lower coefficient.
for n in (2,3,5):
    D=2**n
    Id=np.eye(D)
    dims=[2]*n
    H=kron(Z,Z,*[I]*(n-2))
    A=kron(X,Z,*[Z]*(n-2))
    B=kron(Y,I,*[Z]*(n-2))
    E,V,F=spectral(H)
    eta=.73
    r=(Id+eta*B)/D
    a=eta**2/D
    for h in np.linspace(.005,np.pi/4,18):
        rm,rp=evolve(F,r,-h),evolve(F,r,h)
        assert drop(rm-rp,dims)<tol and norm2(rm-rp)>0
        assert abs(drop(rm-r,dims)+drop(rp-r,dims)-4*a*(1-np.cos(2*h))**2)<tol
        W=partial(rp-r,dims,1)
        assert np.linalg.norm(W,ord='nuc')/2+tol>=norm2(rp-rm)/(8*np.sqrt(2*n*a))
    avg=np.mean([drop(evolve(F,r,t+.39)-evolve(F,r,t),dims) for t in np.pi*np.arange(40)/40])
    assert abs(avg-norm2(evolve(F,r,.39)-r))<tol
    h=.0005
    rm,rp=evolve(F,r,-h),evolve(F,r,h)
    ratio=16*a*(drop(rm-r,dims)+drop(rp-r,dims))/norm2(rp-rm)**2
    assert abs(ratio-1)<1.e-6
print('F7-F8: sharp curve, average and separating readout; small-h ratio %.7f'%ratio)

L=np.diag([1,0,-1])
H=kron(L,L,np.eye(3))+kron(np.eye(3),L,L)
E,V,F=spectral(H)
r=state(ket(0,27)+ket(13,27))
change=evolve(F,r,np.pi/2)-r
assert drop(change,[3]*3)<tol and abs(norm2(change)-2)<tol
print('Two-body three-level counterexample passed.')

# F9. Span of single translates after extraction of blocks, then products.
def block_dimensions(H):
    _,_,F=spectral(H)
    blocks=[]
    for t in [0.,.271,.829,1.5]:
        for op in [I,X,Y,Z]:
            a=evolve(F,kron(op,I),-t)
            blocks.extend(a.reshape(2,2,2,2).transpose(0,2,1,3).reshape(4,2,2))
    v,s,w=np.linalg.svd(np.array(blocks).reshape(-1,4),full_matrices=False)
    k=int((s>1e-9).sum())
    basis=w[:k].reshape(k,2,2)
    T2=np.array([a@b for a in basis for b in basis]).reshape(-1,4)
    return k,int(np.linalg.matrix_rank(T2,tol=1e-9))
for H,expected in [(kron(X,I),(1,1)),(kron(Z,Z),(2,2)),
                   (kron(Z,Z)+kron(I,X),(3,4)),(kron(X,X)+kron(Y,Y)+kron(Z,Z),(4,4))]:
    assert block_dimensions(H)==expected
print('F9: all four single-translate block dimensions passed.')

# One common history, three fixed choices of omitted qubit. The coherent and
# dephased inputs give the same result for every ordered product below.
H=kron(Z,Z,I)+kron(I,Z,Z)+kron(Z,I,I)
E,V,F=spectral(H)
u=ket(0,8)
v=ket(7,8)
r=state(u+v)
mix=(state(u)+state(v))/2
assert norm2(evolve(F,r,.75)-r)>.5
for cut in range(3):
    z=kron(*(Z if j==cut else I for j in range(3)))
    for trial in range(5):
        word=np.eye(8)
        U=np.eye(8)
        last=0.
        for t in np.sort(rng.random(5)):
            M=rng.normal(size=(8,8))+1j*rng.normal(size=(8,8))
            # Set to identity on omitted site, keep full joint action elsewhere.
            B=partial(M,[2]*3,cut)
            B=np.linalg.qr(B)[0]
            order=[i for i in range(3) if i!=cut]+[cut]
            perm=list(np.argsort(order))
            C=kron(B,I).reshape([2]*6).transpose(perm+[i+3 for i in perm]).reshape(8,8)
            assert np.linalg.norm(z@C-C@z)<tol
            word=evolve(F,C,-t)@word
            U=C@F(lambda x:np.exp(-1j*x*(t-last)))@U
            last=t
        assert abs(np.trace((r-mix)@word))<tol
        assert np.linalg.norm(word-F(lambda x:np.exp(1j*x*last))@U)<tol
print('F9: 15 ordered five-gate words, including auxiliary interference, passed.')
