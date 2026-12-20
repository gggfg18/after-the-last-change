"""P1–P4. Finite checks supplement the general proofs in pulse.md."""
from math import cos, sin, pi, sqrt, asin
import numpy as np

rng = np.random.default_rng(572)
phi = (1 + sqrt(5)) / 2


def ket(n, i):
    return np.eye(n, dtype=complex)[:, i]


def adj(x):
    return x.conj().T


def proj(x):
    return np.outer(x, x.conj())


def hs2(x):
    return np.linalg.norm(x, "fro")**2


def rand_proj(n, rank):
    x = rng.normal(size=(n, n)) + 1j*rng.normal(size=(n, n))
    q = np.linalg.qr(x)[0][:, :rank]
    return q@adj(q)


def U(v, phase):
    return np.eye(len(v)) + (np.exp(-1j*phase)-1)*proj(v)


def reset(ops, rho):
    assert np.allclose(sum(adj(k)@k for k in ops), np.eye(len(rho)))
    return sum(k@rho@adj(k) for k in ops)


def slow(d, gap):
    v = ket(d, -1)
    plus = (ket(d, 0)+v)/sqrt(2)
    rho = np.eye(d)/d
    pre = reset([np.outer(plus, ket(d, j)) for j in range(d)], rho)
    assert np.allclose(pre, proj(plus))
    for j, P in enumerate([proj(plus)] + [rand_proj(d, i) for i in range(d+1)]):
        weight = (hs2(proj(v)@P@(np.eye(d)-proj(v))) +
                  hs2((np.eye(d)-proj(v))@P@proj(v))) / d
        assert weight <= .5/d + 1e-12
        if j == 0:
            assert abs(weight-.5/d) < 1e-12
        for t in [1., phi]:
            u = U(v,gap*t)
            q = hs2(u@P-P@u)/d
            assert abs(q-4*weight*sin(gap*t/2)**2) < 1e-12
    for budget in [.05,.5,1.,1/gap]:
        u = U(v,gap*budget)
        tv = abs(np.linalg.eigvalsh(u@pre@adj(u)-pre)).sum()/2
        assert abs(tv-abs(sin(gap*budget/2))) < 1e-12


def fib(n):
    a,b = 0,1
    for _ in range(n):
        a,b = b,a+b
    return a


def fast(r,n,theta,k,tensor):
    # Tensor order: first hidden index, then local index.
    l = r+1
    d = 2*l if tensor else r+2
    a = ket(d,r)
    b = ket(d,r+1)
    v = sin(theta)*a+cos(theta)*b
    Om = 2*pi*fib(n)
    root = np.diag([1/sqrt(r)]*r+[0.]*(d-r))
    w = sin(theta)**2/(4*r)
    def local(P):
        if tensor:
            return np.kron(np.eye(2),P)
        K = np.zeros((d,d),complex)
        K[:l,:l] = P
        return K
    pivot = proj((ket(l,0)+ket(l,-1))/sqrt(2))
    Ps = [pivot]+[rand_proj(l,i) for i in range(l+1)]
    for j, s in enumerate(Ps):
        P = local(s)
        if not tensor and j % 2:
            P += proj(b)
        weight = hs2(proj(v)@P@root)
        assert weight <= w + 1e-12
        if j == 0:
            assert abs(weight-w) < 1e-12
        for t in (1.,phi):
            u = U(v,Om*t)
            q = hs2((u@P-P@u)@root)
            assert abs(q-4*weight*sin(Om*t/2)**2)<1e-12
    eps = 4*w*sin(pi*fib(n)*phi)**2
    assert (4*pi/3)**2 <= eps*Om**2/(4*w) <= pi**4
    for p in (.25,1.,2.,5.):
        M = w*Om**p
        Lp = M**(2/(p+2))*eps**(p/(p+2))
        assert 1 < Lp/w < 4*pi**4
    ops = [local(np.outer(ket(l,-1),ket(l,j))) for j in range(l)]
    if not tensor:
        ops.append(proj(b))
    pre = reset(ops,root@root)
    assert np.allclose(pre,proj(a))
    P = local(proj(ket(l,0))) if tensor else proj(b)
    R = np.eye(d)-2*P
    for phase in (0.,pi):
        t = np.linalg.matrix_power(R@U(v,phase),k)
        observed = np.trace(P@t@pre@adj(t)).real
        assert abs(observed-(0 if phase==0 else sin(2*k*theta)**2)) < 2e-12
    return k*pi/Om


def fixed_moments():
    # P3: for each target epsilon use the first allowed frequency above
    # threshold. This checks the two-sided order beyond a Fibonacci subsequence.
    r, k, B, M0 = 3, 2, 1., .1
    for p in (.5,1.,1.5,2.,4.):
        ratios = []
        for e in (1e-10,1e-14,1e-21,1e-25):
            if p<2:
                n = 2
                while 2*pi*fib(n)<(4*pi**4*M0/e)**(1/(p+2)):
                    n+=1
                Om = 2*pi*fib(n)
                theta = asin(2*sqrt(r*M0/Om**p))
                assert k*theta <= pi/4 and k*pi/Om<=B
                actual = 4*(M0/Om**p)*sin(pi*phi**(-n))**2
                assert actual<=e
                tv = sin(2*k*theta)**2
            else:
                d = r+2
                gap = sqrt(d*e)/phi
                assert gap**p/(2*d)<=M0 and 2/d*sin(gap*phi/2)**2<=e
                tv = abs(sin(B*gap/2))
            ratios.append(tv/e**min(.5,p/(p+2)))
        assert min(ratios)>0 and max(ratios)<5*min(ratios)
        print("P3 p =",p,"range of TV / predicted power:",min(ratios),max(ratios))


def blocks():
    for d in (4,7,12):
        # Diagonal algebra: r*=1, T(K)=K/sqrt(d), ||T||=1.
        ops = [proj(ket(d,i)) for i in range(d)]
        assert sum(np.linalg.norm(K,ord=2)**2 for K in ops)==d
        assert abs(sum(hs2(K/sqrt(d)) for K in ops)-1)<1e-12
        # A full block: T(K)=first row, ||T||=1. Repeated hidden
        # multiplicities do not change the sum d.
        for multiples in (1,3):
            ops = [np.kron(np.eye(multiples),np.outer(ket(d,0),ket(d,i)))
                   for i in range(d)]
            assert np.allclose(sum(adj(K)@K for K in ops),np.eye(d*multiples))
            assert sum(np.linalg.norm(K[0])**2 for K in ops)==d


if __name__ == "__main__":
    for d in (2,4,11):
        for gap in (.005,.2,1.):
            slow(d,gap)
    budgets = [fast(r,n,z/k,k,tensor)
               for tensor in (False,True) for r in (1,3,7)
               for n in (2,5,9,13) for k in (1,2,6)
               for z in (.02,.21,pi/4)]
    print("P1–P2:",len(budgets),"fast cases, total waits",min(budgets),max(budgets))
    fixed_moments()
    blocks()
    print("P4: row and diagonal Hilbert maps, repeated blocks passed.")

