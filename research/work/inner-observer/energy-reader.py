"""Finite checks for B1-B11. Run with python -B -W error energy-reader.py."""
from itertools import product
import numpy as np
from scipy.special import airy, ai_zeros
from scipy.linalg import eigh_tridiagonal

rng = np.random.default_rng(22422)
directions = (1, -1)
X = np.array([[0., 1.], [1., 0.]])
Z = np.diag([1., -1.])


def gates(d):
    """S outer index, R inner index. Memory isometries read via Kraus blocks."""
    j = np.arange(1, d)
    es = np.r_[np.arange(d), np.arange(d)+1]
    ks = {}
    for a in directions:
        m = np.zeros((2*d, 2*d))
        m[0, 0] = m[-1, -1] = 2**-.5
        m[j, j] = m[d+j-1, d+j-1] = .5
        m[j, d+j-1] = m[d+j-1, j] = .5*a
        assert np.all(es[:, None]*m == m*es)
        ks[a] = m
    assert np.allclose(sum(m.T@m for m in ks.values()), np.eye(2*d))
    return es, ks


def params(u, m):
    c = 1-2.**(1-m)
    eta = u[:-1] @ u[1:]
    b0 = .5*(u[0]**2+u[-1]**2)
    b1 = .5*(u[0]**2-u[-1]**2)
    all_error = max(c*(b0+abs(b1)), .5*(c*b0+np.hypot(1-eta, c*b1)))
    return c, eta, b0, b1, all_error


def branch_check(u, state, phases, common=False):
    """Direct conditional amplitudes, including final local density matrices."""
    d = len(u)
    m = len(phases)+1
    es, ks = gates(d)
    c, eta, b0, b1, error = params(u, m)
    z, x = ((state.conj()@A@state).real for A in (Z, X))
    b = b0+b1*z
    target, actual, flips = [], [], {}
    local = 0.
    for answers in product(directions, repeat=m):
        v = np.kron(state, u)
        r = 1.
        for j, a in enumerate(answers):
            if j:
                if common:
                    v = v*np.exp(-1j*es*phases[j-1])
                else:
                    v[d:] *= np.exp(-1j*phases[j-1])
                r *= .5*(1+a*answers[j-1]*(1 if common else np.cos(phases[j-1])))
            v = ks[a]@v
        w = v.reshape(2, d)
        rho = w@w.conj().T
        p = np.trace(rho).real
        q = .5*(1+answers[0]*x)*r
        assert abs(p - (.5*(1-b+answers[0]*eta*x)*r + b/(2**m))) < 3e-14
        target.append(q)
        actual.append(p)
        h = tuple(a*g for a, g in zip(answers[1:], answers[:-1]))
        flips[h] = flips.get(h, 0.)+p-q
        if b0 == 0:
            s = np.outer(state, state.conj())
            eta2 = u[:-2]@u[2:]
            ds = X@s@X
            ds[0,1] *= eta2
            ds[1,0] *= eta2
            predicted = .25*r*(s+ds+answers[0]*eta*(X@s+s@X))
            if answers[0] != answers[-1]:
                predicted = Z@predicted@Z
            ideal = .5*q*(np.eye(2)+answers[-1]*X)
            if common:
                # Common free evolution leaves the stable pointer fixed.
                # Undo the final physical S rotation in both descriptions.
                undo = np.diag([1., np.exp(1j*sum(phases))])
                rho = undo@rho@undo.conj().T
            assert np.max(abs(predicted-rho)) < 2e-14
            local += .5*sum(abs(np.linalg.eigvalsh(ideal-rho)))
    assert abs(sum(actual)-1) < 2e-14
    tv = .5*sum(abs(np.subtract(target, actual)))
    flip = .5*sum(abs(v) for v in flips.values())
    assert tv <= error+2e-14
    assert flip <= c*(b0+abs(b1))+2e-14
    if b0 == 0:
        assert local <= (1-eta2)/4+(1-eta)/2+2e-14
    return tv, flip, local


def trial_checks():
    checks = 0
    for d in range(1, 8):
        for m in range(1, 5):
            for guard in (False, True):
                if guard and d < 3:
                    continue
                u = rng.uniform(.05, 1., d)
                if guard:
                    u[[0,-1]] = 0.
                u /= np.linalg.norm(u)
                c, eta, b0, b1, risk = params(u, m)
                v = rng.normal(size=2)+1j*rng.normal(size=2)
                v /= np.linalg.norm(v)
                phases = rng.uniform(-np.pi, np.pi, m-1)
                _, _, local = branch_check(u, v, phases)
                _, _, local1 = branch_check(u, v, [])
                assert abs(local-local1) < 3e-14
                same = branch_check(u, v, phases, True)
                now = branch_check(u, v, [0.]*(m-1))
                assert np.max(abs(np.subtract(same, now))) < 3e-14
                z = c*b1/np.hypot(1-eta,c*b1)
                costs = []
                for zz in [z, -1., 1.]:
                    state = np.sqrt([(1+zz)/2, (1-zz)/2])+0j
                    costs.append(branch_check(u, state, [np.pi]*(m-1)))
                assert abs(max(r[0] for r in costs)-risk) < 3e-14
                assert abs(max(r[1] for r in costs)-c*(b0+abs(b1))) < 3e-14
                checks += 7
    print("B1-B6/B8: direct branch checks", checks)


def finite_optima():
    for d in (1, 2, 3, 4, 12, 30, 85):
        for m in (1, 2, 4, 24, 100):
            c = 1-2.**(1-m)
            diag = np.zeros(d)
            diag[0] -= c/2
            diag[-1] -= c/2
            vals, vec = eigh_tridiagonal(diag, np.full(d-1, .5))
            u = abs(vec[:, -1])
            assert max(abs(u-u[::-1])) < 1.e-12
            err = .5*(1-vals[-1])
            if m == 1 or m == 100:
                assert abs(err-.5*(1-np.cos(np.pi/(d+(m==1))))) < 1.e-13
            assert abs(params(u, m)[-1]-err) < 2.e-13
            for _ in range(12):
                w = rng.uniform(0,1,d)
                w /= np.linalg.norm(w)
                assert params(w, m)[-1] >= err-2.e-13
            if d==3 and m==2:
                print(f"B7: d=3 m=2 all-record optimum {err:.10f}")


def mean_cost():
    a = -ai_zeros(1)[0][0]
    K = a**3/27
    for m in (1, 2, 5, 100):
        c = 1-2.**(1-m)
        beta = 1/(1+c)
        for n in (20, 80, 320, 1280):
            k = np.arange(12*n, dtype=float)
            u = airy((2*a/3)*(k+beta)/n-a)[0]
            u /= np.linalg.norm(u)
            mu = k@(u**2)
            # eta tail includes last-to-zero jump. Compute via squares.
            D = np.diff(np.r_[0.,u,0.])@np.diff(np.r_[0.,u,0.])
            p = u[0]**2
            Dc = D+c*p
            eps = max(c*p, .25*(c*p+np.hypot(D,c*p)))
            vals = np.r_[0.,u,0.]
            knots = np.r_[0., k+beta, len(k)+beta]
            step = np.diff(knots)
            l, r = vals[:-1], vals[1:]
            A = np.sum((r-l)**2/step)
            seg = step*(l*l+l*r+r*r)/3
            L = seg.sum()
            M = np.sum(knots[:-1]*seg+step**2*(l*l+2*l*r+3*r*r)/12)
            assert abs(Dc-A)<1.e-13
            assert M <= mu+beta+1.e-10
            assert A*M**2 >= 4*K*L**3-1.e-10
            assert abs(eps-K/(mu+beta)**2)*mu**4 < 5
            assert abs(eps-params(u,m)[-1]) < 3.e-13
        print(f"B9-B10: m={m} beta={beta:.7f} scaled trial {eps*(mu+beta)**2:.7f}")


if __name__ == "__main__":
    trial_checks()
    finite_optima()
    mean_cost()
