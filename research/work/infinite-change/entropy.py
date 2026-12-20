"""Numerical checks for entropy.md in k_B = hbar = c = 1 units.
Run python -B -W error entropy.py. These finite checks do not prove convergence.
"""
import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.optimize import brentq, minimize
from scipy.special import expit

S0 = np.log(2.0)


def cost(p, A, b, s):
    """Equation (2), with stable evaluation at s << A b^(p-1)."""
    A, b, s = np.broadcast_arrays(A, b, s)
    d = (p - 1) * s / (p * A)
    q = p / (p - 1)
    b_safe = np.where(b == 0, 1.0, b)
    warm = b**p * np.expm1(q * np.log1p(d / b_safe**(p - 1)))
    return A * np.where(b == 0, d**q, warm)


def spectrum(p):
    # Integrate mode occupations and entropy directly. Omitted exponential
    # tail above x = 70 is negligible compared with quadrature tolerances.
    density, K = {2: (1 / (2*np.pi), np.pi/12),
                  4: (1 / (4*np.pi**2), np.pi**2/60)}[p]
    def integrate(f):
        return density * quad(lambda x: x**(p-2)*f(x), 0, 70,
                              epsabs=1e-12, epsrel=1e-12, limit=200)[0]
    P = integrate(lambda x: x/np.expm1(x))
    J = integrate(lambda x: x/np.expm1(x) - np.log(-np.expm1(-x)))
    assert_allclose([P, J], [K, p*K/(p-1)], rtol=1e-11)
    if p == 2:
        n, tau, b = 17, 5.2, 0.7
        assert_allclose(cost(p, K*tau, b, n*S0),
                        b*n*S0 + 3*(n*S0)**2/(np.pi*tau), rtol=1e-13)
    print(f"p={p} mode integrals: P={P:.12f}, J={J:.12f}")


def allocation(p, A, b, S=S0):
    """Find the common threshold in a window of piecewise constant slots."""
    def service(T):
        return p*A/(p-1) * np.maximum(0, T**(p-1) - b**(p-1))
    high = 2*max(b.max(), ((p-1)*S/(p*A.sum()))**(1/(p-1)))
    T = brentq(lambda t: service(t).sum() - S, 0, high, xtol=1e-15)
    return service(T)


def constrained(f, jac, total, size, floor=0.):
    result = minimize(f, np.full(size, total/size), jac=jac, method="SLSQP",
                      constraints={"type": "eq", "fun": lambda x: x.sum()-total,
                                   "jac": lambda x: np.ones_like(x)},
                      bounds=[(floor, total)]*size, options={"ftol": 1e-13})
    if not result.success:
        raise RuntimeError(result.message)
    return result


def windows(p):
    A = np.array([.3, .7, .4, 1.2, .6])
    b = np.array([.05, .15, .6, 1.4, .3])
    S = 1.3
    f = lambda s: cost(p, A, b, s).sum()
    jac = lambda s: (b**(p-1) + (p-1)*s/(p*A))**(1/(p-1))
    s = allocation(p, A, b, S)
    fit = constrained(f, jac, S, len(A))
    assert_allclose(fit.x, s, atol=2e-6)
    assert_allclose(fit.fun, f(s), atol=1e-10)
    print(f"p={p} window: energy={f(s):.10f}, SLSQP error={abs(fit.fun-f(s)):.2e}")

    # Equation (4): use geometric temperatures in successively longer slots.
    T = np.exp2(-np.arange(1., 33.))
    b = T / 4
    lengths = S0*(p-1)/(p*(T**(p-1)-b**(p-1)))
    assert_allclose(cost(p, lengths, b, S0), lengths*(T**p-b**p), rtol=1e-13)
    assert np.all(lengths*(T**p-b**p) <= S0*T)
    assert lengths[-1] > lengths[0] and S0*T.sum() < S0


def overlapping(p, B, n=40):
    # There are n+B arrivals. Service the first n by their respective deadlines.
    j = np.arange(n+B-1)
    A, b = .5 + (j % 5)/3, .08 + (j % 7)/10
    flows = np.zeros((n, len(j)))
    for i in range(n):
        I = slice(i, i+B)
        flows[i, I] = allocation(p, A[I], b[I])
    assert_allclose(flows.sum(axis=1), S0, atol=1e-12)
    service = flows.sum(axis=0)
    after_arrival = np.arange(1, n+B+1) - np.r_[0., np.cumsum(service)]/S0
    # Between arrivals backlog decreases monotonically. Immediately before
    # each (unit) arrival the backlog is after_arrival minus one.
    assert after_arrival.min() >= 1-1e-10 and after_arrival.max() <= B+1e-10
    standalone = cost(p, A, b, flows).sum()
    joint = cost(p, A, b, service).sum()
    ratio = joint/standalone
    assert 1/B-1e-12 <= ratio <= B**(1/(p-1))+1e-12
    print(f"p={p} B={B} joint / standalone={ratio:.7f}")


def powers(p):
    # Dyadic sum ratios at and above both critical exponents.
    n = np.arange(2**15, 2**17, dtype=float)
    def ratio(a, q=None):
        A = n**a * np.expm1(a*np.log1p(1/n))
        b = 0. if q is None else n**(-a*q)
        blocks = cost(p, A, b, S0)
        return blocks[2**15:].sum()/blocks[:2**15].sum()
    observed = [ratio(p), ratio(p+1), ratio(3*p, 1/(3*p)), ratio(3*p, 2/(3*p))]
    target = [1., 2**(-1/(p-1)), 1., .5]
    assert_allclose(observed, target, rtol=1e-4)
    print(f"p={p} dyadic block ratios={np.round(observed, 6)}")


def swap():
    b = np.array([.8, .5, .35, .28, .15])
    delta = .22
    budget = -np.log1p(-delta)
    scale = brentq(lambda a: -np.log1p(-a*b).sum()-budget, 0., .5/b.max())
    e = scale*b
    gaps = b*(np.log1p(-e)-np.log(e))
    assert_allclose(expit(-gaps/b), e, atol=1e-12)
    assert_allclose(np.prod(1-e), 1-delta, atol=1e-12)
    # Enumerate x,y in {00, 01, 10, 11} with independent unbiased x.
    prob = np.array([1-e, e, 1-e, e])/2
    work = np.array([0., -1., 1., 0.])[:, None]*gaps
    assert_allclose(work.max(axis=0), gaps)
    mean = (work*prob).sum(axis=0)
    assert_allclose(mean, gaps*(.5-e))
    h = -e*np.log(e) - (1-e)*np.log1p(-e)
    relative = -.5*np.log(4*e*(1-e))
    assert_allclose(mean/b, S0-h+relative, atol=1e-12)
    fit = constrained(lambda z: -b @ np.log(np.expm1(z)),
                      lambda z: b/np.expm1(-z), budget, len(b), floor=1e-12)
    assert_allclose(-np.expm1(-fit.x), e, atol=2e-7)
    assert_allclose(fit.fun, gaps.sum(), atol=1e-10, rtol=1e-10)
    print(f"SWAP: success={np.prod(1-e):.6f}, Wmin={gaps.sum():.10f}, "
          f"SLSQP error={abs(fit.fun-gaps.sum()):.2e}")


if __name__ == "__main__":
    for p in (2, 4):
        spectrum(p)
        windows(p)
        for B in (1, 2, 5):
            overlapping(p, B)
        powers(p)
    swap()
    print("All numerical checks passed.")

