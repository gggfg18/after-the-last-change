"""Finite checks for appendix I. NumPy only. No simulations of actual data."""
from math import pi
import numpy as np

close = np.testing.assert_allclose


def stationary():
    h = .85
    c = 1.2
    x = np.linspace(0., 7., 97)
    for interval in (.1, .7, 2.):
        u = h*(x+c)/2
        v = u+h*interval/2
        a = np.sinh(u)**2
        b = np.sinh(v)**2
        lapse = 2/h*(1/np.tanh(u)-1/np.tanh(v))
        kernel = 1/(a*b*lapse**2)
        target = h**2/(4*np.sinh(h*interval/2)**2)
        close(kernel, target, atol=1e-10, rtol=1e-10)
        H = h/np.tanh(u)
        Hp = -.5*h*h/a
        close(H**2+2*Hp, h*h, atol=1e-12)
    print("I1 stationary nonconstant H checked at 291 point pairs")


def cuts():
    # Synthetic prefix norms. A late near-cancellation defeats a naive bound.
    ends = np.array([.1, .33, .33001, .69, .87])
    H = .72
    E = np.array([.05, 1.e4, .1, .2, .3])
    discount = np.exp(-H*ends)
    cost = discount @ np.diff(np.r_[0., E])
    avg = (discount-np.exp(-H*np.r_[ends[1:], 1.])) @ E/H
    assert avg < cost/H and np.max(discount*E) > cost*1000.
    print("I2 discounted prefix max %.4f mean %.6f <= %.6f" %
          (np.max(discount*E), avg, cost/H))
    # Poincare for a qubit acquiring phase from two correlated draws.
    covariance = np.array([[2., -.4], [-.4, 1.]])
    for amplitude in (1.e-3, .05, 1.):
        v = amplitude*np.array([-.6, .4])
        q = v @ covariance @ v
        assert -np.expm1(-q) <= q


def gauss_kl(a, b):
    s = np.linalg.slogdet
    return .5*(np.trace(np.linalg.solve(b, a))-len(a)+s(b)[1]-s(a)[1])


def split():
    # Synthetic early, crossing and late modes. Numbers are not a sky model.
    n, j = 14, 4
    cols = list(range(j+1, n))
    groups = np.arange(n)
    M0 = np.eye(n)+.55**abs(groups[:, None]-groups[None, :])
    w = np.zeros(n)
    w[j] = 1.
    w[cols] = -np.linalg.solve(M0[j+1:, j+1:], M0[j+1:, j])
    close((M0 @ w)[cols], 0., atol=1.e-13)
    R = np.vstack((w, np.eye(n)[cols]))
    P = np.diag((groups > j) & (groups % 3 != 0)).astype(float)
    active = np.diag(groups != j).astype(float)
    rng = np.random.default_rng(133)
    v = rng.normal(size=(n, 3))
    v /= np.linalg.norm(v)
    for lam in (.1, .01, .001, .0001):
        Z = lam*.25*(v @ v.T)
        Z[:j+1, :j+1] += .2*np.eye(j+1)
        M = M0+Z
        L = lam*active + P @ Z @ P
        G = M-L
        assert np.linalg.eigvalsh(G-M/2).min() > 0
        assert np.linalg.eigvalsh(L+np.eye(n)-active).min() > lam/2
        close((G+L), M, atol=1.e-12)
        key = R @ G @ R.T
        ref = np.zeros_like(key)
        ref[1:, 1:] = (M0-lam*active)[j+1:, j+1:]
        ref[0, 0] = key[0, 0]
        assert np.linalg.norm(key[0, 1:]) < 2*lam*np.linalg.norm(w)
        kl = gauss_kl(key, ref)
        assert 0 <= kl < lam**2
        assert 1-2*lam <= key[0, 0]/(w @ M @ w) <= 1
        print("I5 Gaussian split lambda=%g conditional KL=%.4e" % (lam, kl))


def readout():
    # Finite-dimensional Fourier readout and numerical reference integral.
    weights = np.array([.2, .5, .3])
    variance = np.array([.3, 1.6, 5.])
    L = 40.

    def info(p):
        assert p.min() > 0
        close(p.sum(axis=1), 1., atol=1.e-11, rtol=0)
        return weights @ (p*np.log(p/(weights @ p))).sum(axis=1)

    x = np.linspace(-20., 20., 40001)
    raw = np.exp(-x[None, :]**2/(2*variance[:, None]))
    goal = info(raw/raw.sum(axis=1)[:, None])
    last = 0.
    for n in (16, 64, 256, 1024, 4096):
        a = np.arange(n)
        coeff = (1-a/n)*np.exp(-2*pi*pi*variance[:, None]*(a/L)**2)
        probs = (2*np.fft.fft(coeff, axis=1).real-1)/n
        val = info(probs)
        assert last < val < goal
        print("I6 Fourier readout n=%d I=%.8f scalar=%.8f" % (n, val, goal))
        last = val
    assert goal-last < .005

    def slope(x):
        y = np.zeros_like(x)
        u = x[(x > 0) & (x < 1)]
        y[(x > 0) & (x < 1)] = np.exp(4-1/(u*(1-u)))*(1-2*u)/(u*(1-u))**2
        return y
    rawcost, net = [], []
    for end in (4, 12, 24, 48):
        t = np.arange(4096*end)/4096
        fp = slope(t)+np.exp(-end)*slope(t/end)/end
        rawcost.append(np.sum(fp**2)/4096)
        net.append(np.exp(.55*(t-end)) @ (fp**2)/(4*pi*4096))
    assert np.all(np.diff(net)<0) and net[-1] < 1.e-10
    assert max(rawcost)/min(rawcost) < 1.1
    print("I6 end-price coefficient %.7g -> %.7g versus raw %.6f" %
          (net[0], net[-1], rawcost[-1]))


if __name__ == "__main__":
    stationary()
    cuts()
    split()
    readout()
