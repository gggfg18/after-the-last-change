"""Independent finite and quadrature checks for thermal-branch.md.
The infinite-volume KMS and modular arguments are analytical, not inferred from these tests.
"""
import math
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

rng = np.random.default_rng(62203)
pi = np.pi


def matrix(n):
    return rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))


def pospower(a, p):
    val, vec = np.linalg.eigh(a)
    assert np.min(val) > 0
    return (vec * (val ** p)) @ vec.conj().T


def norm1(a):
    assert np.max(abs(a - a.conj().T)) < 3.e-10
    return sum(abs(np.linalg.eigvalsh(a)))


def povm(n, m, sharp=False):
    if sharp:
        u, _ = np.linalg.qr(matrix(n))
        return [u[:, i::m] @ u[:, i::m].conj().T for i in range(m)]
    xs = [matrix(n) for _ in range(m)]
    xs = [a @ a.conj().T for a in xs]
    z = pospower(sum(xs), -.5)
    return [z @ x @ z for x in xs]


def peak(g):
    if g == 0:
        return 0.0
    return brentq(lambda v: math.sin(g * v) * math.tanh(v) - g * math.cos(g * v),
                  0, pi / (2 * g), xtol=2.e-14)


def envelope(g, p, m=2):
    a = max(0., min(1., (m * p - 1) / (m - 1)))
    u = min(peak(g), np.arccosh(1 / a) if a > 0 else math.inf)
    return math.sqrt(m - 1) * math.sin(g * u) / math.cosh(u)


def measure(rho, es, obs, g):
    # Explicit matrix computation; the energy unit is chosen so that beta=hbar=1.
    rt = pospower(rho, .5)
    states = [rt @ e @ rt for e in es]
    ut = pospower(rho, 1j*g)
    delta = [ut @ s @ ut.conj().T - s for s in states]
    t = np.array([.5*norm1(d) for d in delta])
    r = np.array([s.trace().real for s in states])
    q = np.array([np.trace(rho @ b).real for b in obs])
    c = np.array([np.trace(b @ s).real for b, s in zip(obs, states)])
    assert abs(sum(r)-1) + abs(sum(q)-1) < 1.e-10
    assert np.max(abs(sum(states)-rho)) < 1.e-10
    return r, q, c, t


def binary():
    cases = 0
    x = np.array([[0., 1.], [1., 0.]])
    obs = [(np.eye(2)+s*x)/2 for s in (1, -1)]
    for g in (.01, .1, .4, 1., 2., 10., 37.):
        u_star = peak(g)
        for p0 in (.5, .55, .75, .9, .98, .9999, 1.):
            u = min(u_star, np.arccosh(1/(2*p0-1)) if p0 > .5 else math.inf)
            rho = np.diag([math.exp(u), math.exp(-u)])/(2*math.cosh(u))
            _, _, c, t = measure(rho, obs, obs, g)
            assert sum(c) >= p0 - 2.e-12
            assert abs(sum(c) - (1+1/math.cosh(u))/2) < 1.e-11
            assert abs(sum(t) - envelope(g, p0)) < 1.e-11
            assert sum(t) <= 2*g*math.sqrt(p0*(1-p0))+1.e-10
            cases += 1
        y = np.linspace(0., 1., 10001)
        v = np.arccosh(1 / np.sqrt(y[1:]))
        f = np.r_[0., y[1:]*np.sin(g*v)**2]
        upper = np.where(y <= 1 / np.cosh(u_star)**2,
                         (np.sin(g*u_star)/np.cosh(u_star))**2, f)
        assert np.max(f - upper) < 1.e-11
        assert np.max(np.diff(upper)) < 1.e-11
        assert np.max(np.diff(upper, 2)) < 1.e-11
    rho = np.diag([.8, .2])
    v = np.ones(2)/np.sqrt(2.)
    z = np.linalg.solve(rho, v)
    r = 1 / (v @ z)
    report = np.outer(z, z) / (z @ z)
    fail = rho - r*np.outer(v, v)
    assert np.linalg.eigvalsh(fail)[0] > -1.e-12
    assert np.linalg.norm(report @ fail) < 1.e-12
    assert 0. < v @ report @ v < 1.
    assert norm1(pospower(rho, 1j) @ np.outer(v, v) @ pospower(rho, -1j)
                 - np.outer(v, v)) > .1
    print(f"B4-B5: {cases} exact binary examples and seven concavity grids; rare report OK")


def random_checks():
    count = 0
    for n in (2, 4, 8):
        for m in sorted({2, n}):
            for k in range(60):
                # Energy eigenbasis. Some states near maximally mixed, others highly biased.
                w = np.exp(rng.normal(size=n) * (1.e-3 if k % 4 == 0 else 1.5))
                w /= sum(w)
                rho = np.diag(w)
                es = povm(n, m, bool(k%3))
                obs = es if k%5 else povm(n, m)
                g = 10.**rng.uniform(-2., 1.)
                r, q, c, t = measure(rho, es, obs, g)
                p = sum(c)
                kd = 4*(1+g*g)
                assert sum(t)**2 <= kd*(1-p*p)+1.e-10
                assert sum(t) <= envelope(g, p, m) + 1.e-9
                assert np.all((t/r)**2 <= kd*(1-c*c/(r*q)) + 1.e-9)
                # B1 in the standard Hilbert-Schmidt representation.
                freq = np.log(w[:, None]/w[None, :])
                for a, b in zip(es, obs):
                    x = a @ np.diag(np.sqrt(w))
                    z = b @ np.diag(np.sqrt(w))
                    lhs = np.vdot(z, x.conj().T)
                    rhs = np.vdot(z, x/np.cosh(freq/2)).real
                    assert abs(lhs-rhs) < 1.e-11
                # Move the mean away from the Gibbs state without changing the commutant POVM.
                eta = 10.**rng.uniform(-6., -1.)
                y = matrix(n)
                s = y @ y.conj().T
                s = (1-eta)*rho + eta*s/s.trace().real
                rt = pospower(s, .5)
                err = np.linalg.norm(rt - np.diag(np.sqrt(w)))
                assert err*err <= norm1(s-rho)+1.e-10
                vs, us = np.linalg.eigh(s)
                entropy = vs @ np.log(vs) - np.real(np.diag(s)) @ np.log(w)
                assert err*err <= entropy+1.e-10
                ut = pospower(rho, 1j*g)
                branches = [rt @ a @ rt for a in es]
                eps = max(0., 1-sum(np.trace(a@b).real for a, b in zip(obs, branches)))
                assert math.sqrt(max(0., 1-p)) <= math.sqrt(eps)+err+1.e-9
                test = sum(norm1(ut @ x @ ut.conj().T - x) for x in branches)/2
                assert test <= 2*err+math.sqrt(2*kd)*(math.sqrt(eps)+err)+1.e-9
                count += 1
    print(f"B1, B3-B7: {count} finite ensembles including perturbed means")


def fourier():
    for m in (3, 5, 17, 29):
        v = np.fft.fft(np.eye(m), axis=0)/np.sqrt(m)
        es = [np.outer(y, y.conj()) for y in v]
        for r in (.018, .36, .5):
            rho = np.diag([r] + [(1-r)/(m-1)]*(m-1))
            g = .41
            _, _, c, t = measure(rho, es, es, g)
            assert abs(sum(c) - (np.sqrt(r)+np.sqrt((m-1)*(1-r)))**2/m) < 2.e-12
            theory = 2*np.sqrt(r*(1-r))*abs(np.sin(g/2*np.log(r*(m-1)/(1-r))))
            assert abs(sum(t)-theory) < 2.e-12
    print("B6: 12 Fourier label ensembles OK")


def ir():
    beta = 2*pi
    # Continuum model density k^2 exp(-k) with nonzero infrared coefficient.
    # Test the B10 dual displacement norm, not existence of a compact source with this density.
    f = lambda k: .5 * (-math.expm1(-beta*k))*math.exp(-k)/k
    mass = quad(f, 0, np.inf, epsabs=1.e-12)[0]
    assert abs(mass-.5*math.log1p(beta)) < 1.e-11 and mass <= beta/2
    prev, prev_thermal = 0., 0.
    for n in (2, 5, 15, 50, 150):
        dual = quad(f, 1/n, n, epsabs=1.e-12)[0]
        thermal = quad(lambda k: .5*math.exp(-k)/k/math.tanh(beta*k/2), 1/n, n)[0]
        assert prev < dual < mass and prev_thermal < thermal
        prev, prev_thermal = dual, thermal
        k = np.geomspace(1/n, n, 97)
        a = 1./np.sqrt(-np.expm1(-beta*k))
        b = np.exp(-beta*k/2)*a
        z, xi = rng.normal(size=(2,len(k))) + 1j*rng.normal(size=(2,len(k)))
        M = lambda x: np.r_[a*x,b*x.conj()]
        assert abs(np.vdot(M(xi), M(z)).imag-np.vdot(xi/a,a*z).imag) < 1.e-10
    assert mass-prev < beta/300.
    print("B9-B10: doubled symplectic phases, five cutoffs, dual norm squared %.8f" % mass)


def corner_tests():
    # Standard finite representation as HS matrices. Include rank-deficient
    # vectors on both sides and examples with a nonzero right support loss.
    cases, residuals = 0, 0
    for n in (6, 9):
        for rank in (2, n):
            for mode in (0, 1):
                x = matrix(n)[:, :rank] @ matrix(n)[:rank, :]
                x /= np.linalg.norm(x)
                left = np.arange(n) % 3
                right = (np.arange(n) % 3 if mode == 0 else
                         np.r_[np.zeros(n-2, dtype=int), 1, 2])
                y = x*(left[:, None] == right[None, :])
                eps = np.linalg.norm(x-y)**2
                u, s, v = np.linalg.svd(x, full_matrices=False)
                w, h, z = np.linalg.svd(y, full_matrices=False)
                d = np.count_nonzero(h > 1.e-11)
                u, s, v = u[:, :rank], s[:rank], v[:rank]
                w, h, z = w[:, :d], h[:d], z[:d]
                a = (s[:, None]*v) @ z.conj().T
                b = u.conj().T @ w * h
                root = s[:, None]/h[None, :]
                r = np.linalg.norm(x - x @ z.conj().T @ z)**2
                residuals += int(r > 1.e-6)
                assert abs(np.linalg.norm(a)**2 + r - 1.) < 1.e-11
                lhs = np.linalg.norm(root*b - a/root)**2
                direct = np.linalg.norm(w.conj().T @ (x-y) @ v.conj().T)**2
                assert abs(lhs-direct) < 1.e-10 and lhs <= eps+1.e-10
                assert np.linalg.norm(a-b)**2+r <= eps+1.e-10
                for g in (.13, 1., 2., 8.):
                    unitary = (u*s**(2j*g)) @ u.conj().T
                    t = 0.
                    for j in range(3):
                        part = x[:, right == j]
                        rho = part @ part.conj().T
                        t += .5*norm1(unitary @ rho @ unitary.conj().T-rho)
                    vec = np.linalg.norm((root**(2j*g)-1)*a)
                    assert t <= math.sqrt(max(0., 1-r))*vec + r + 1.e-11
                    if g >= 1:
                        k = brentq(lambda z0: g/math.tan(g*z0)-1/math.expm1(z0),
                                   1.e-6, pi/(2*g))
                        coeff = 2*math.sin(g*k)/(-math.expm1(-k))
                        assert vec*vec+r <= coeff*coeff*eps+1.e-10
                    cases += 1
    assert residuals > 0
    print(f"B12-B14: {cases} support-corner tests including nonzero residuals OK")


if __name__ == "__main__":
    binary()
    random_checks()
    fourier()
    ir()
    corner_tests()
