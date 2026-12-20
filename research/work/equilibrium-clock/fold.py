"""Finite verification of fold.md, including the identity before optimization."""
import math
import numpy as np
from numpy.linalg import eigvalsh
from scipy.integrate import quad
from scipy.linalg import toeplitz


pi = np.pi


def data(b, x, c, count):
    r = np.arange(1, count+1, dtype=float)
    phases = np.outer(r, x)
    t = np.tanh(b*x/2)
    moments = (np.cos(phases) + 1j*t*np.sin(phases)) @ c
    E = (x*t)@c
    return moments, E


def lower(b, moments):
    m = len(moments)
    r = np.arange(1,m+1)
    L = (2*b/(b*b+r*r))*(1-moments.real) - (2/r+2*r/(b*b+r*r))*moments.imag
    h1 = L.sum() + 4*moments.imag.sum()/(m+1) - (b/m)**2 - 4*b/(m+1)
    return h1, L, toeplitz(np.r_[0., L/2])


def direct(rng):
    # H1-H2. Includes x above a turn and exactly on a turn.
    cases = 0
    for b in (.02, .8, 4., 7.):
        for x in (.03, 1., pi, 5., 2*pi, 8., 4*pi, 18.4):
            for m in (1,6,13):
                moments, E = data(b, np.array([x]), np.ones(1), m)
                h1, L, D = lower(b, moments)
                a = rng.normal(size=m+1)
                a /= np.linalg.norm(a)
                freqs = np.arange(m+1)
                def integrand(u):
                    K = abs(a@np.exp(1j*freqs*u))**2
                    return K*(1+math.sinh(b*(u-x/2))/math.sinh(b*x/2))
                value, err = quad(integrand, 0, x, epsabs=1.e-10,
                                  epsrel=1.e-11, limit=350)
                assert err < 1.e-7
                assert abs(E - a@D@a - np.tanh(b*x/2)*value) < 1.e-8
                assert h1 <= E + 1.e-11 and eigvalsh(D)[-1] <= E+1.e-10
                theta = x % (2*pi)
                g = (theta-pi+pi*np.sinh(b*(theta-pi))/np.sinh(pi*b)) if theta else 0.
                f = pi*(np.cosh(pi*b)-np.cosh(b*(pi-theta)))/np.sinh(b*pi)
                folded = f+np.tanh(b*x/2)*g
                assert folded+(x-theta)*np.tanh(b*x/2) <= E+1.e-10
                if x < 2*pi:
                    assert abs(folded-E) < 1.e-10
                cases += 1
    print("H1-H2: %d folded-gap and independent quadrature tests passed." % cases)


def quantum(rng):
    # Compare direct Gibbs-state Lüders energy and complex moments with the bounds.
    for n in (2,4,7):
        for b in (.05,.3,.7,1.5):
            for width in (1., 5., 9., 15.):
                h = np.sort(width*rng.random(n))
                h -= h.min()
                V = np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]
                p = np.exp(-b*h)
                p /= p.sum()
                rho = np.diag(p)
                read = np.zeros((n,n), complex)
                C = np.zeros(40, complex)
                for vec in V.T:
                    Q = np.outer(vec,vec.conj())
                    read += Q@rho@Q
                    for r in range(1, 41):
                        u = np.diag(np.exp(1j*r*h))
                        C[r-1] += np.trace(rho@Q@u@Q@u.conj())
                E = np.trace(np.diag(h)@(read-rho)).real
                h1,L,D = lower(b,C)
                vals = np.array([eigvalsh(D[:k,:k])[-1] for k in (2,6,13,26,41)])
                assert np.min(np.diff(vals)) >= -1.e-10
                assert max(h1,vals[-1]) <= E+1.e-10
                x = np.abs(h[:,None]-h[None,:]).reshape(-1)
                c = (p[:,None]*(abs(V)**2@(abs(V)**2).T)).reshape(-1)
                moments, E2 = data(b,x,c,40)
                assert np.max(abs(C-moments)) < 1.e-10
                assert abs(E-E2) < 1.e-10
    print("H3: 48 direct quantum energy and nested matrix comparisons passed.")


def profiles():
    # H4. These short trials test scale and signs, not the limiting theorem.
    M = (12,20,28,36,44,52)
    for b,x in ((.6,2.8),(.6,4.2)):
        scaled = []
        for m in M:
            C,E = data(b,np.array([0.,x]),np.array([.5,.5]),m)
            _,_,D = lower(b,C)
            gap = E - eigvalsh(D)[-1]
            assert gap > 0
            if x < pi:
                # Chebyshev witness via direct evaluation and a finite DFT.
                size = 4*m+4
                u = 2*pi*np.arange(size)/size
                z = (2*np.cos(u)-1-np.cos(x))/(1-np.cos(x))
                k = m//2
                samples = np.polynomial.chebyshev.chebval(z,[0.]*k+[1.])*np.exp(1j*k*u)
                coeffs = np.fft.fft(samples)/size
                assert np.max(abs(coeffs.imag)) < 1.e-10*np.linalg.norm(coeffs)
                assert np.linalg.norm(coeffs[m+1:]) < 1.e-10*np.linalg.norm(coeffs)
                a = coeffs.real[:m+1]
                scale = np.sqrt(m)*np.tan(x/4)**(2*m)
            else:
                u = np.ones(m//2+1)
                a = np.convolve(u,u)
                scale = 1/m
            a /= np.linalg.norm(a)
            witness = E-a@D@a
            assert gap <= witness+1.e-11
            scaled.append(gap/scale)
        assert min(scaled) > .001 and max(scaled) < 50
        print("H4: X=%.1f; scaled residual over M=12..52: %.5f to %.5f."
              % (x,min(scaled),max(scaled)))


if __name__ == '__main__':
    seed = np.random.default_rng(23108)
    direct(seed)
    quantum(seed)
    profiles()
