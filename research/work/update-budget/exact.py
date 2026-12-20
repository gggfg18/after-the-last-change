"""Checks for exact.md and sharpturn.md. Numerical tests do not prove the bounds."""
from math import asinh, exp, log, sqrt
from random import Random

import numpy as np
from scipy.integrate import quad_vec
from scipy.linalg import expm, expm_frechet


def close(a, b):
    np.testing.assert_allclose(a, b, rtol=2e-9, atol=2e-10)


def ell(a, b):
    return a*np.log(a/b) - a + b


def phi(a, b):
    return log(a/b) - 1 + b/a


def check_identity():
    rng = Random(2717)
    for _ in range(1200):
        f, g = [exp(rng.uniform(-4, 4)) for _ in range(2)]
        b, c, d, e = [rng.uniform(.03, .97) for _ in range(4)]
        u, w = f*b, g*c
        alpha = rng.choice([-3., -.6, .25, 1., 1.7])
        s = sqrt(u*w)
        r = asinh(alpha*(u-w)/(2*s))
        x, y = s*exp(r), s*exp(-r)
        D = f*ell(b,d)+g*ell(c,e)
        close(ell(x,f*d)+ell(y,g*e), ell(x,u)+ell(y,w)+D
              +(x-u)*log(b/d)+(y-w)*log(c/e))
        close(abs(x-u)+abs(y-w), abs(alpha-1)*abs(u-w))
        P = b*ell(f,g)+c*ell(g,f)
        close((u-w)*log(u/w), P+(u-w)*log(b/c)+(b-c)*(f-g))
        close(P, f*b*phi(f,g)+g*c*phi(g,f))


def check_single_direction():
    """Z2/Z6: extreme flow imbalance and progressively rarer labels."""
    rng = Random(661)
    M = 24.
    for _ in range(5000):
        f = 1.
        ratio = rng.uniform(0.,85.)
        g = exp(-ratio)
        b,c,d,e = [exp(rng.uniform(-60.,0.)) for _ in range(4)]
        u, w = f*b, g*c
        alpha = rng.choice([-4.,-1.,-.2,.2,1.,2.5])
        flow = alpha*(u-w)
        one_way = f*d + g*e
        if flow != 0:
            ref = f*d if flow > 0 else g*e
            one_way += abs(flow)*(log(abs(flow)/ref)-1)
        D1 = f*ell(b,d)+g*ell(c,e)
        D2 = f*ell(b,e)+g*ell(c,d)
        D = D1+D2
        const = 1+abs(alpha)*(1+max(log(abs(alpha)),0.))
        majorant = max(-alpha,0.)*u*ratio+const*(u+w+f*d+g*e+D)
        assert one_way <= majorant*(1+1e-11)
        assert f*d+g*e <= (4*u+2*D)*(1+1e-11)
        assert w <= (2*g*e+2*D)*(1+1e-11)
        eq = ell(w,f*d)+ell(u,g*e)
        close(eq, u*ratio+f*ell(b,e)-f*e+g*e+ell(w,f*d))
        if ratio > M:
            P = b*ell(f,g)
            assert (1-2/(M-1))*P <= (eq+2*D)*(1+1e-11)
            assert u*ratio <= (P+u)*(1+1e-11)
        else:
            P = b*ell(f,g)+c*ell(g,f)
            close(eq, P+D2+(f-g)*(d-c+b-e))


def check_path_labels():
    """Three-state biased cycle. Label depends on both endpoints and jump parity."""
    n, T, delta = 3, 1.25, .08
    gen = np.zeros((2*n, 2*n))
    marked = np.zeros_like(gen)
    for i in range(2*n):
        for side, rate, back in [(1, 2., .5), (-1, .5, 2.)]:
            j = n*(1-i//n) + (i+side)%n
            gen[i,j] = rate
            marked[i,j] = rate*phi(rate,back)
        gen[i,i] = -sum(gen[i])
    # Row k is the initial state k, a column is a final state plus parity.
    tags = np.fromfunction(lambda k,j: (k*j + k + j//n) % n,
                           (n,2*n), dtype=int)
    weights = np.asarray([(tags == z)*(1-delta)+delta/n for z in range(n)])
    prob, marked_expect = expm_frechet(T*gen, T*marked)
    endpoint_mass = prob[:n]/n
    pi = (weights*endpoint_mass).sum(axis=(1,2))
    info = (weights*endpoint_mass*np.log(weights/pi[:,None,None])).sum()
    exact_G = (weights*marked_expect[:n]/n).sum(axis=(1,2))
    close(exact_G.sum(), T*(2.-.5)*log(4.))

    def integrand(t):
        forward = expm(t*gen)[:n]/n
        backward = weights @ expm((T-t)*gen).T

        def label_given(i,j):
            return sum((forward[:,i+n*p]*backward[:,:,j+n*(p^(i!=j))]).sum(axis=1)
                       for p in [0,1])*n

        out = np.zeros((3,n))
        for i in range(n):
            j = (i+1)%n
            f, g = 2/n, .5/n
            b, c = label_given(i,j), label_given(j,i)
            d, e = label_given(i,i), label_given(j,j)
            for p in (b,c,d,e):
                close(p.sum(), 1.)
                assert np.min(p) >= delta/n - 1e-12
            out[0] += b*ell(f,g)+c*ell(g,f)
            out[1] += f*ell(b,d)+g*ell(c,e)
            out[2] += f*ell(b,e)+g*ell(c,d)
        return out

    values, err = quad_vec(integrand, 0, T, epsabs=2e-12)
    assert err < 1e-8
    close(values[0],exact_G)
    for row in values[1:]:
        assert 0 < row.sum() <= info+1e-10
    assert info < log(n)
    print("Path label tests", np.round(values.sum(axis=1), 8), "I =", round(info,8))


def constants(a):
    A = a*a
    plus = (A-1)/log(A)
    minus = plus/A
    I = log(plus)-1+1/plus
    close(I, log(minus)-1+1/minus)
    h = log(a)
    close(I, h/np.tanh(h)-1+log(np.sinh(h)/h))
    return plus, minus, I


def F(v):
    return (v-1)**2/(4*v)


def check_menu(a, masses):
    """Evaluate the cumulative-coordinate construction with an atomic budget."""
    plus, minus, I = constants(1.08*a)
    A = a*a
    H = 9.
    E = exp(H)
    C = .75/I
    C0 = .3*C
    tp, tm = [4*(u-1)/u**2 for u in (plus,minus)]
    Y = C*log(1/tp) if plus > 2 else 0.
    # Freeze step velocities on these intervals. First and last are tails.
    cuts = np.linspace(-10*C, 0., 101)
    if Y > 0:
        cuts = np.r_[cuts,np.linspace(0, Y, 21)[1:]]
    mid = (cuts[1:]+cuts[:-1])/2
    p = np.minimum(25., 1/np.sqrt(1-tp*np.exp(mid/C)))
    q = np.where(mid < 0, 1/np.sqrt(1-tm*np.exp(mid/C)), 0.)
    lp = np.where(mid < 0, F(p), (p+1/p)/2)
    lq = np.zeros_like(lp)
    lq[mid<0] = F(q[mid<0])
    limit = max(lp@np.diff(cuts), lq@np.diff(cuts))
    assert limit < 1
    P = np.r_[1.,np.where(mid < 0, p, 2*p),0.]
    Q = np.r_[1.,q,0.]
    W = P-A*Q
    assert np.count_nonzero(np.diff(np.signbit(W))) == 1
    total = C*W[:-1]@np.diff(np.exp(np.r_[-np.inf,cuts]/C))
    assert total > 0
    d = -cuts[0]
    assert (1-A)*C*exp(Y/C)+total*(E-1)*exp(-C0*H/C) > 0
    for r in np.linspace(0,C0*H,31):
        def weighted(lo,hi):
            grid = np.r_[lo, cuts[(lo<cuts)&(cuts<hi)],hi]
            idx = np.searchsorted(cuts,(grid[1:]+grid[:-1])/2)
            return C*W[idx]@np.diff(np.exp(grid/C))
        lhs = exp(-r/C)*weighted(r-C0*H-d,r+Y)
        assert lhs >= exp(-C0*H/C)*total-1e-10

    for mass in masses:
        mass = mass*C0*H
        n = len(mass)
        dx = (E-1)/n
        r = np.r_[0.,np.cumsum(mass)]
        # Sample shifts as a diagnostic. The existence proof takes a finer grid.
        candidates = np.linspace(-Y,C0*H+d,401)
        shifts = np.r_[candidates, r[::8], r[::8]-Y]
        best = -np.inf
        for s in shifts:
            l, b = r[:-1]-s, r[1:]-s
            idx = np.searchsorted(cuts,l)
            crossing = idx != np.searchsorted(cuts,b)
            prefix = l<=0.
            fold = (l>0.) & (b<=Y)
            vp = np.ones(n)
            vq = np.ones(n)
            direct = prefix & ~crossing
            back = fold & ~crossing
            vp[direct] = P[idx[direct]]
            vq[direct] = Q[idx[direct]]
            vp[back] = P[idx[back]]/2
            late = 1+dx*(vp[prefix].sum()+2*vp[fold].sum())
            early = 1+dx*vq[prefix].sum()
            cp = F(vp[prefix])@mass[prefix]+(1+2*F(vp[fold]))@mass[fold]
            cq = F(vq[prefix])@mass[prefix]
            assert max(cp,cq) <= limit+1e-10
            best = max(best,late-A*early)
        assert best > 0
    print("Menu a =",a,"fold =",Y>0,"cost <=",round(limit,8))


if __name__ == "__main__":
    check_identity()
    check_single_direction()
    check_path_labels()
    rng = np.random.default_rng(911)
    n = 512
    tests = [np.eye(n)[i] for i in (0,n//2,n-1)]
    tests += [np.zeros(n), np.ones(n)/n]
    tests += [rng.dirichlet(np.ones(n)*t) for t in (.1, .5, 2.)]
    for a in [1.4, 2., 4.]:
        check_menu(a, tests)
    print("a = 2 coefficient",1/constants(2.)[2])
    print("X1-X8 and Z2/Z6 checks passed")
