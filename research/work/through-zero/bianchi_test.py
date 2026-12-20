"""D–E. Independent finite checks of tensor signs and principal matrices.

Complex-step differentiation is along the algebraic directions specified
by E4. It does not differentiate a fitted time series or an inverse lapse.
"""
from itertools import combinations
import numpy as np

rng = np.random.default_rng(3245)
eta = np.diag([-1.,1.,1.,1.])
dot = np.einsum
pairs = list(combinations(range(4),2))
Lambda = 9./4.
c = np.sqrt(1.5)
eps = 1.e-24


def inf(x):
    return np.max(np.abs(x))


def stars(P,H,q):
    r = Lambda*eta+np.outer(q,q)
    L = -H*P*(eta+4*np.outer(q,q)/P**2)
    a = dot("ac,bd->abcd",eta,r)+dot("bd,ac->abcd",eta,r)
    b = dot("ac,bd->abcd",eta,eta)
    w = a/2-np.trace(eta@r)*b/6
    R = w-w.swapaxes(2,3)
    return L,R,q@eta@q+P**2


def transform(P,H,y):
    # Rapidity vector supplied through its spatial sinh components.
    gamma = np.sqrt(1+y@y)
    g = np.eye(4)
    g[0,0],g[0,1:],g[1:,0] = gamma,y,y
    g[1:,1:] += np.outer(y,y)/(1+gamma)
    assert inf(g.T@eta@g-eta)<3.e-14
    q = P*g[:,0]
    L0 = -P*H*np.diag([3.,1.,1.,1.])
    R0 = np.zeros((4,)*4)
    for i,j in pairs:
        value = -(Lambda-P**2)/3 if i==0 else (Lambda+P**2/2)/3
        R0[i,j,i,j] = R0[j,i,j,i] = value
        R0[i,j,j,i] = R0[j,i,i,j] = -value
    return q,g@L0@g.T,dot('ai,bj,ck,dl,ijkl->abcd',g,g,g,g,R0,optimize=True)


def chain(P,H,dH,q,L):
    dL,dR,dmu = [],[],[]
    for a in range(4):
        ds = q[a]/P
        P1 = P-1j*eps*3*H*P*ds
        H1 = H+1j*eps*dH*ds
        l,r,m = stars(P1,H1,q+1j*eps*L[a])
        dL.append(l.imag/eps)
        dR.append(r.imag/eps)
        dmu.append(m.imag/eps)
    return np.array(dL),np.array(dR),np.array(dmu)


def residuals(q,L,R,dL,dR):
    # D4 and D5, including spatial equations not used in the evolution.
    r = Lambda*eta+np.outer(q,q)
    current = dot("e,db->bde",q,L)-dot("d,eb->bde",q,L)
    div = dot("ab,abcde->cde",eta,dR)
    cyclic = dR+dR.transpose(1,2,0,3,4)+dR.transpose(2,0,1,3,4)
    curlL = dL-dL.swapaxes(0,1)+dot("dcab,d->abc",R,eta@q)
    divL = dot("ab,abc->c",eta,dL)-r@eta@q
    return max(map(inf,(div-current,cyclic,curlL,divL))),inf(div+current)


def tensors():
    worst,negative = 0.,0.
    n = 0
    for radius in (1.,1.01,1.4,2.,4.,9.):
        P = c/radius**3
        for sign in (-1,1):
            H = sign*np.sqrt(.75-1/radius**2+1/(4*radius**6))
            dH = 1/radius**2-P**2/2
            for y in [np.zeros(3),*rng.uniform(-2.,2.,(15,3))]:
                q,L,R = transform(P,H,y)
                ls,rs,mu = stars(P,H,q)
                dL,dR,dmu = chain(P,H,dH,q,L)
                err,bad = residuals(q,L,R,dL,dR)
                worst = max(worst,abs(mu),inf(ls-L),inf(rs-R),inf(dmu),err)
                negative = max(negative,bad)
                assert inf(dot("ac,abcd->bd",eta,R)-Lambda*eta-np.outer(q,q))<1.e-10
                # Off the comparison manifold, use a perturbed gradient
                # and a perturbed, independently supplied scalar Hessian.
                x = q+P*rng.uniform(-.2,.2,4)
                M = L+rng.uniform(-1.,1.,(4,4))
                M = (M+M.T)/2
                ls,rs,mu = stars(P,H,x)
                *_,dmu = chain(P,H,dH,x,M)
                worst = max(worst,inf(dmu-2*(M-ls)@eta@x+8*H*mu*x/P))
                proj0 = np.hypot(P,np.linalg.norm(x[1:]))
                assert abs(proj0-x[0]-mu/(proj0+x[0]))<2.e-14
                n+=1
    assert worst<1.e-9 and negative>.1
    print(f"D4-D5/E2-E4: {n} frame tests and {n} off-shell tests, max error {worst:.3g}; wrong sign {negative:.3g}")


def principal():
    # Three coefficient matrices for 6 Riemann pairs, 4 Hessian columns
    # and the additional scalar deficit. Rows come directly from D4-D6.
    n = 6*6+4*4+1
    A = np.zeros((3,n,n))
    for block in range(6):
        def slot(i,j):
            return 6*block+pairs.index((i,j))
        for i in range(1,4):
            for j in range(1,4):
                if i==j:
                    continue
                A[j-1,slot(0,i),slot(min(j,i),max(j,i))] += 1 if j<i else -1
        for i,j in combinations(range(1,4),2):
            A[i-1,slot(i,j),slot(0,j)] += 1
            A[j-1,slot(i,j),slot(0,i)] -= 1
    for k in range(36,52,4):
        for i in range(1,4):
            A[i-1,k,k+i] += 1
            A[i-1,k+i,k] += 1
    assert np.array_equal(A,A.swapaxes(-2,-1))
    for N in (0.,.25,1.,1.75):
        for x in rng.normal(size=(12,3)):
            a = dot("i,ijk->jk",N*x,A)
            spectrum = np.linalg.eigvalsh(a)
            speed = N*np.linalg.norm(x)
            assert inf(spectrum-np.repeat([-speed,0.,speed],[16,21,16]))<2.e-13
            z,dz = rng.normal(size=(2,n))
            value = ((z+1j*eps*dz)@a@(z+1j*eps*dz)).imag/eps
            assert abs(value-2*z@a@dz)<5.e-13
    print("D6/E5: 53-component principal matrices symmetric, 48 symbols and energy identities passed")


if __name__=="__main__":
    tensors()
    principal()
