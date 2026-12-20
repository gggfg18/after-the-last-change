"""B2–B8. Pointwise checks of exterior equations in a spatial normal frame.

At the chosen point E^i=dx^i, Gamma=0. The 3D curvature and the first
derivatives of the independent fields need not vanish. The input describes
jets, not claims about existence of solutions with arbitrary initial data.
"""
from itertools import permutations

import numpy as np

eps = np.zeros((4,)*4)
for perm in permutations(range(4)):
    eps[perm] = (-1)**sum(i > j for k,i in enumerate(perm) for j in perm[k+1:])
eps3 = eps[0, 1:, 1:, 1:]
eta = np.array([-1,1,1,1])
e = np.diag([0.,1.,1.,1.])
dot = np.einsum
rng = np.random.default_rng(3208)


def rnd(*shape):
    return rng.integers(-3,4,shape).astype(float)


def sym(*shape):
    a = rnd(*shape,3,3)
    return a+a.swapaxes(-2,-1)


def Q(a):
    return np.trace(a)**2-np.trace(a@a)


def full(k, dk, b, db, m, p, q, v):
    # dK[a,i,j], dB[a,i,j] use derivative index first, including a=0.
    omega = np.zeros((4,4,4))
    omega[0,1:,1:] = k
    omega[1:,0] = -omega[0,1:]
    omega[1:,1:,1:] = dot('ijm,mk->ijk',eps3,b)
    dw = np.zeros((4,4,4,4))
    dw[0,1:,:,1:] = dk.transpose(1,0,2)
    dw[1:,0] = -dw[0,1:]
    dw[1:,1:,:,1:] = dot('ijm,amk->ijak',eps3,db)
    raw = dw+dot('ika,k,kjb->ijab',omega,eta,omega)
    f = raw-raw.swapaxes(-1,-2)
    # 3D Riemann curvature from a symmetric bilinear form on bivectors.
    f[1:,1:,1:,1:] += dot('ijm,mn,abn->ijab',eps3,m,eps3)
    w = dot('ija,j,jb->iab',omega,eta,e)
    torsion = w-w.swapaxes(-1,-2)
    conn = dot('dabc,ijkl,ka,lbc->ijd',eps,eps,e,torsion)/2
    # Dual components of three-forms, so d=0 means the coefficient of Omega.
    pi = np.r_[p,v-q]
    dphi = np.r_[0.,q]
    sigma = dot('dabc,ijkl,ja,kb,lc->id',eps,eps,e,e,e)/6
    assert np.array_equal(sigma,np.diag([1.,0.,0.,0.]))
    assert not (sigma@dphi).any()
    dpi = rnd(4,4)
    dpi[0,0] = 0
    assert (sigma*dpi).sum() == 0
    source = dot('dabc,ijkl,ja,kb,c,l->id',eps,eps,e,e,dphi,pi)/2
    source += ((pi*eta)@pi/2)*sigma
    residual = dot('dabc,ijkl,ja,klbc->id',eps,eps,e,f)/4+source-2.25*sigma
    return conn,residual,torsion


def predicted(k, dk, b, m, p, q, v):
    H = 2*np.trace(m)+Q(k)-4.5-p*p-q@q
    momentum = dot('jji->i',dk[1:])-dot('ijj->i',dk[1:])-p*q
    coef = np.zeros((4,4))
    coef[:,0] = np.r_[(H-Q(b)+v@v)/2,momentum]
    return coef


def rank():
    z = np.zeros((3,3))
    dz = np.zeros((4,3,3))
    maps = [[],[],[],[]]
    for r in np.eye(9).reshape(9,3,3):
        dk = dz.copy()
        dk[0] = r
        def jet(K=z,dK=dz,B=z):
            return full(K,dK,B,dz,z,0.,np.zeros(3),np.zeros(3))
        conn,_,torsion = jet(B=r)
        cols = (jet(K=r)[0],conn,torsion,jet(dK=dk)[1]-jet()[1])
        for a,c in zip(maps,cols):
            a.append(c.ravel())
    ranks = [np.linalg.matrix_rank(a) for a in maps]
    assert ranks == [3,3,9,9]
    print("B3-B4: ranks 3,3,9,9 for K,B constraints, full torsion and time derivative of K")


def variations():
    # Small integers and dyadic factors permit exact binary equality.
    n = 0
    for _ in range(48):
        k,dk,b,db,m = sym(),sym(4),sym(),sym(4),sym()
        dk[0] = 0.
        p,q,v = float(rnd()),rnd(3),rnd(3)
        conn,actual,_ = full(k,dk,b,db,m,p,q,v)
        assert not conn.any()
        assert np.array_equal(actual,predicted(k,dk,b,m,p,q,v))
        # Enforce regular spatial constraints on this jet.
        for i,d in enumerate(predicted(k,dk,b,m,p,q,v)[1:,0]):
            dk[i+1,(i+1)%3,(i+1)%3] += d
        m[0,0] += (4.5+p*p+q@q-Q(k))/2-np.trace(m)
        z = np.zeros((3,3))
        assert not predicted(k,dk,z,m,p,q,np.zeros(3)).any()
        u = np.array([1.,2.,-1.])
        for B,V in ((np.outer(u,u),np.zeros(3)),
                    (2*np.eye(3)+np.outer(u,u),np.array([6.,6.,0.]))):
            assert Q(B)==V@V
            for theta in (-1.,0.,.5,1.):
                DB = theta*db+np.outer(rnd(4),B.ravel()).reshape(4,3,3)
                conn,actual,_ = full(k,dk,theta*B,DB,m,p,q,theta*V)
                assert not conn.any() and not actual.any()
                n+=1
        # Separate the new source from its compensating torsion.
        assert full(k,dk,z,db,m,p,q,V)[1][0,0] == 36.
        assert full(k,dk,B,db,m,p,q,np.zeros(3))[1][0,0] == -36.
    print(f"B5-B6/B8: 48 off-shell, {n} scaled residuals and 96 negative controls passed")


def curvature(g,dg,ddg):
    # Independent Christoffel calculation; derivative indices come first.
    inv = np.linalg.inv(g)
    dinv = -dot("ai,xij,jb->xab",inv,dg,inv)
    def low(m):
        return (m.swapaxes(-3,-2)+np.moveaxis(m,-3,-1)-m)/2
    ch = inv @ low(dg).reshape(len(g),-1)
    ch = ch.reshape(dg.shape)
    dch = dot("xai,ibc->xabc",dinv,low(dg))+dot("ai,xibc->xabc",inv,low(ddg))
    ric = dot("aabc->bc",dch)-dot("caba->bc",dch)
    ric += dot("aad,dbc->bc",ch,ch)-dot("acd,dba->bc",ch,ch)
    return ric,ch


def regular():
    for N in (.25,.5,1.,2.):
        for _ in range(12):
            grad = rnd(4)
            k,kt,hn = sym(),sym(),sym()
            hh = sym(3,3)
            hh = hh+hh.swapaxes(0,1)
            hric,_ = curvature(np.eye(3),np.zeros((3,3,3)),hh)
            g = np.diag([-N*N,1.,1.,1.])
            dg,ddg = np.zeros((4,)*3),np.zeros((4,)*4)
            dg[:,0,0] = -2*N*grad
            dg[0,1:,1:] = 2*N*k
            ddg[:,:,0,0] = -2*np.outer(grad,grad)
            ddg[1:,1:,0,0] -= 2*N*hn
            ddg[1:,1:,1:,1:] = hh
            ddg[0,0,1:,1:] = 2*N*kt+2*grad[0]*k
            ddg[1:,0,1:,1:] = 2*N*sym(3)+2*dot('a,ij->aij',grad[1:],k)
            ddg[0,1:,1:,1:] = ddg[1:,0,1:,1:]
            ric,ch = curvature(g,dg,ddg)
            assert np.array_equal(ric[1:,1:],hric+(kt-hn)/N+np.trace(k)*k-2*k@k)
            p,pt,q = float(rnd()),float(rnd()),rnd(3)
            phi2 = np.zeros((4,4))
            phi2[0,0] = N*pt+grad[0]*p
            phi2[1:,1:] = sym()
            wave = dot("ij,ij->",np.linalg.inv(g),phi2-dot("kij,k->ij",ch,np.r_[N*p,q]))
            assert N*wave==-pt+grad[1:]@q+N*(np.trace(phi2[1:,1:])-p*np.trace(k))
    print("B7: 48 regular metric and scalar jets passed an independent Ricci and wave check")


if __name__=="__main__":
    rank()
    variations()
    regular()
