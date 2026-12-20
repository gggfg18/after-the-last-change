"""Finite checks for queries.md. Python 3, NumPy, no network or external files."""
from itertools import combinations, product
from math import comb
import numpy as np

rng = np.random.default_rng(20261217)
adj = lambda x: x.conj().T
sq = lambda x: np.vdot(x, x).real
tr = lambda x: np.trace(x).real
def close(a, b):
    assert np.max(np.abs(a-b)) < 1e-9
def check(a,b):
    assert a < b + 1e-8, (a, b)

def phase_set(q, h):
    # Polynomial residue field modulo a primitive monic polynomial.
    # Exhaustive search used only for small prime q.
    for c in product(range(q), repeat=h):
        digits = np.eye(h, dtype=int)[0]
        table = {}
        for t in range(q**h-1):
            if tuple(digits) in table:
                break
            table[tuple(digits)] = t
            digits = (np.roll(digits, 1)*np.array([0]+[1]*(h-1))-digits[-1]*np.array(c)) % q
        else:
            if np.array_equal(digits, np.eye(h, dtype=int)[0]):
                exps = np.array([table[(x,1)+(0,)*(h-2)] for x in range(q)])
                return np.exp(2j*np.pi*exps/(q**h-1))
    raise AssertionError("No primitive polynomial found")

for q,h in [(5,2),(7,2),(11,2),(7,3),(5,3)]:
    z = phase_set(q,h)
    f = np.mean(z[None,:]**np.arange(1,q**h-1)[:,None],axis=1)
    check(np.max(np.abs(f)), (h-1)/np.sqrt(q))

def gram_group(V):
    m, d, q = len(V), *V[0].shape
    R = [np.eye(d)-v@adj(v) for v in V]
    Y, W = [], []
    T = np.eye(d, dtype=complex)
    C = np.zeros((m*q, m*q), complex)
    for i in range(m):
        Y.append(adj(T)@V[i])
        T = R[i]@T
        w = V[i]
        for j in range(i+1,m):
            C[j*q:(j+1)*q,i*q:(i+1)*q] = adj(V[j])@w
            w = R[j]@w
        W.append(w)
    X, Y, W = [np.hstack(z) for z in [V,Y,W]]
    close(Y,X@(np.eye(m*q)-adj(C)))
    close(W,X@(np.eye(m*q)-C))
    D = np.eye(d)-adj(T)@T
    close(D,Y@adj(Y))
    close(np.eye(d)-T@adj(T), W@adj(W))
    close(m*q-tr(D),sq(C))
    return X, Y, W, T, C, D

def hill(S,a):
    vals = np.linalg.eigvalsh(S)
    cap = np.clip(vals, 0, a)
    return np.dot(vals-cap/2, cap)

trials = 0
tables = 0
for d,q in [(8,1),(10,2),(9,3),(32,1),(28,2)]:
    for k in [1,2,3,5]:
        trials += 1
        N = 9
        M = N+1
        V0 = np.linalg.qr(rng.normal(size=(d,q))+1j*rng.normal(size=(d,q)))[0]
        U = np.exp(2j*np.pi*rng.random(d))
        V = [V0*(U[:,None]**(-i)) for i in range(M)]
        R = [np.eye(d)-v@adj(v) for v in V]
        p0 = np.arange(1,q+1,dtype=float)
        p0 /= p0.sum()
        sig = np.sqrt(p0)
        eps,eps0 = 0.,0.
        for count in range(1,k+1):
            for table in combinations(range(1,M), count):
                tables += 1
                out = V0
                for i in table:
                    out = R[i]@out
                eps = max(eps, 1-sq(out)/q)
                eps0 = max(eps0, 1-sq(out*sig))
                if q==1:
                    g = lambda n: np.vdot(V0,V[n]).conjugate()
                    amps = []
                    for t in table:
                        amps.append(g(t)-sum(g(t-r)*a for r,a in zip(table,amps)))
                    close(1-sq(out), sq(amps))
                    check(sq(amps), 4*sum(abs(g(t))**2 for t in table))
        check(1+k*(1-eps0), d*max(p0))
        m = (k+1)//2
        blocks = M//m
        sets = [gram_group(V[i*m:(i+1)*m]) for i in range(blocks)]
        for ia,ib in combinations(range(blocks),2):
            W1,W2=sets[ia][2],sets[ib][2]
            check(sq(adj(W2)@W1),m*q*eps)
        check(m*blocks*(1-(1-1/m)*eps)**2/(1+(blocks-1)*eps), d/q)
        check(m*blocks*(1-eps0)**2/(1+(blocks-1)*eps0*(3+np.log(m))**2), d)
        check(max(0.,1-eps-2*np.sqrt(eps))**2*M/(1+M*eps/k), d/q)
        S = np.zeros((d,d),complex)
        offset = 0
        for b in [M%k]+[k]*(M//k):
            if not b:
                continue
            X,Y,W,T,C,D = gram_group(V[offset:offset+b])
            B = X@adj(X)
            check(sq(C),(b-1)*q*eps)
            check(tr(S@D), offset*q*eps)
            delta = eps+2*np.sqrt(eps)
            check(np.maximum(np.linalg.eigvalsh(B-D),0).sum(),delta*b*q)
            for a in [.05, .3, 1., 4.]:
                check(hill(S+B,a)-hill(S,a), tr(S@D)+b*q*(.5+a*delta))
            S += B
            offset += b
        # Random-deletion derivative bound, all 2^k sublists available by hypothesis.
        for p in [.0001,.1,.25,.5,.9,1.]:
            y,dy = V0*sig, np.zeros_like(V0)
            cost = 0.
            for j in range(1,k+1):
                r = np.eye(d)-R[j]
                A = np.eye(d)-p*r
                cost += p*sq(r@y)
                y,dy=A@y,A@dy-r@y
            check(cost,eps0)
            check(sq(dy),eps0/p*min(k,1/p))
            if p==1.:
                check(sq(y-V0*sig),eps0*(2+np.log(k))**2)
        if q==1 and k*eps<1:
            corr = np.array([abs(np.vdot(V0,V[i]))**2 for i in range(1,M)])
            y = k/eps*(1-np.sqrt(k*eps))**2
            check(np.sort(corr)[-k:].sum(),k/y)
            colors=[]
            for j in range(M):
                used={colors[i] for i in range(j) if corr[j-i-1]>1/y}
                colors.append(next(v for v in range(k) if v not in used))
            J=max(colors.count(i) for i in range(k))
            for ell in range(1,5):
                check(J/(1+(J-1)*y**(-ell)), comb(d+ell-1,ell))
print("B1-B9:",trials,"frames,",tables,"query lists, two block bounds, mixed states and deletion checks")
print("B5-B7: five prime-field power sum constructions and tensor rank checks")
best=[]
for D in combinations(range(7),3):
    z = np.exp(2j*np.pi*np.array(D)/7)
    f = np.array([np.mean(z**n) for n in range(7)])
    if np.max(abs(f[1:])**2) <= 2/9+1e-9:
        best.append(D)
        close(1-abs(f[1])**2-abs(f[2]-f[1]**2)**2,35/81)
        close((f[1]**2*np.conj(f[2])).real,-1/27)
assert len(best)==14
print("B10: all 35 triples, 14 optimal. Single 7/9, joint 35/81.")
