"""Finite checks for label-speed.md. Exact rational inequalities in C7 are separate."""
from fractions import Fraction as F
from math import factorial, pi
import numpy as np
from numpy.linalg import norm, svd, eigh
from scipy.optimize import brentq


def adj(a):
    return a.conj().T


def move(x, s):
    u, a, q = svd(x, full_matrices=False)
    return (u * (a * np.exp(2j*s*np.log(a)))) @ q


def kernel(x, b, s):
    return norm(move(x, s) - x * np.exp(2j*s*np.log(b))) / norm(x - np.diag(b))


def dyadic_log(y):
    # Directed binary rounding for the first 1000 terms, then a geometric tail.
    z = (y-1)/(y+1)
    a, b = z.numerator, z.denominator
    assert 0 < a < b
    u, v, scale = a, b, 1 << 80
    lo = 0
    for k in range(1, 2000, 2):
        lo += 2*u*scale // (k*v)
        u *= a*a
        v *= b*b
    tail = 1 + (2*u*scale*b*b) // (2001*v*(b*b-a*a))
    return F(lo, scale), F(lo+1000+tail, scale)


def certificate():
    # C7. The threshold 5 is below pi / (2s).
    cos_lo = sum((-1)**j*F(3, 2)**(2*j)/factorial(2*j) for j in range(6))
    exp_lo = sum(F(5**j, factorial(j)) for j in range(18))
    assert F(3, 10)*cos_lo > 1/(exp_lo-1)
    assert exp_lo/(exp_lo-1) < F(1007,1000)
    for value, bound in zip([F(2), F(200), F(3), F(100,3)], [42,999,104,750]):
        lo, hi = [F(3,10)*x for x in dyadic_log(value)]
        assert 0 < lo <= hi < F(8,5)
        p = sum((-1)**j*(lo if j%2 == 0 else hi)**(2*j+1)/factorial(2*j+1)
                for j in range(6))
        assert p > 0 and p*p > F(bound, 1000)
    a1, a2, b1, b2 = F(2), F(1,3), F(1), F(1,100)
    u = (a1*a1*b1*b1 + a2*a2*b2*b2)/4 + 3*(a1*a1*b2*b2 + a2*a2*b1*b1)/4
    v = a1*a1 + a2*a2 + b1*b1 + b2*b2
    assert (v-F(3017,1000))**2 < 4*(u+2*a1*a2*b1*b2)
    assert (F(42)+3*999+F(104,12)+F(750,36))/3017 > F(1008,1000)**2


def peak(s):
    x = brentq(lambda y: s/np.tan(s*y) - 1/np.expm1(y), 1.e-7, pi/(2*s))
    return x, 2*np.sin(s*x)/(-np.expm1(-x))


def joint(x, s, delta):
    return 2*abs(np.sin(s*x))/(-np.expm1(-2*x))*np.sqrt(
        1/(1-delta) + np.exp(-2*x)/delta)


def test_peak():
    for s in (1, 1.01, 1.3, 2, 3.5, 7, 10, 50):
        x, c = peak(s)
        d = 1/(1+np.exp(x))
        assert abs(joint(x, s, d)-c) < 2.e-10
        assert np.max(joint(np.linspace(1.e-9, 10*pi/s, 25000), s, d)) < c+1.e-8
        assert abs(c-kernel(np.eye(1), np.array([np.exp(-x)]), s)) < 1.e-7


def witness():
    # Optimal left unitary for given singular values and right basis.
    a = np.array([2., 1./3])
    b = np.array([1., .01])
    q = np.array([[1., -np.sqrt(3.)], [np.sqrt(3.), 1.]]) / 2
    u, _, v = svd(b[:, None]*q*a)
    x = ((u@v)*a)@adj(q)
    s = .3
    top = kernel(x,b,s)
    assert 2.018 < top < 2.019 and peak(s)[1] < 2.014
    # C4 exact finite-dimensional formula without building the large matrix.
    h = move(x,s)*np.exp(-2j*s*np.log(b)) - x
    r2 = norm(h,axis=0)**2
    d2 = norm(x-np.diag(b))**2
    for n in (4,64,4096,1000000):
        d = np.ceil(n*r2/(b*b))
        total = norm(x)**2 + (d-1)@(b*b)
        miss = d2 - np.sum(abs(np.diag(x)-b)**2/d)
        length2 = (1-1/d)*b*b + norm(x,axis=0)**2/d
        delta = np.sqrt(length2*r2/d - abs(np.diag(adj(x)@h))**2/(d*d))
        ratio = (d@delta)/np.sqrt(total*miss)
        assert np.isfinite(ratio) and 0 < ratio < top + 1.e-8
    assert abs(ratio-top) < 1.e-5
    return top


def state_checks():
    rng = np.random.default_rng(228341)
    def m(n):
        return rng.standard_normal((n,n)) + 1j*rng.standard_normal((n,n))
    for j in range(96):
        n = 2 + j%6
        r = rng.uniform(-1,1)
        s = 10**r
        x = m(n)
        y = m(n)
        L = np.sqrt(1+s*s) + s
        assert norm(move(x,s)-move(y,s)) <= L*norm(x-y) + 1.e-10
        b = np.exp(rng.uniform(-1,1,n))
        delta = rng.uniform(.01,.99)
        sv = svd(x,compute_uv=False)
        ratio = kernel(x,b,s)
        assert ratio <= np.max(joint(np.abs(np.log(sv[:,None]/b)),s,delta)) + 1.e-10
        # Random system, each column a pure substate. Verify C9 with a unitary
        # guess and a different aggregate. Normalization gives sum of weights 1.
        X = np.eye(n) + m(n)*(0.002 + j*.00005)
        X /= norm(X)
        Y = X + m(n)*.0002
        Y /= norm(Y)
        lam,V = eigh(Y@adj(Y))
        ut = (V*np.exp(1j*s*np.log(lam)))@adj(V)
        t = 0.
        for z in X.T:
            w = ut@z
            t += np.sum(np.abs(np.linalg.eigvalsh(
                np.outer(w,w.conj())-np.outer(z,z.conj()))))/2
        eps = np.sum(abs(X-np.diag(np.diag(X)))**2)
        rootF = svd(adj(X)@Y,compute_uv=False).sum()
        c = peak(s)[1] if s >= 1 else L+1
        assert t <= c*np.sqrt(eps) + (2+c)*np.sqrt(2-2*rootF) + 1.e-10



def limited_spectrum():
    # C10. Verify constrained maxima and the finite scalar-kernel construction.
    n = 50000
    for s in (.01, .1, .5, .99, 1., 1.5, 2., 10.):
        for A in (.25, .75, 1., 1.25, 4.):
            if s < 1 and A > 1:
                continue
            y = A if s < 1 else min(A, peak(s)[0])
            d = 1/(1+np.exp(y))
            c = 2*np.sin(s*y)/(-np.expm1(-y))
            v = joint(np.linspace(1.e-9, A, 10001), s, d)
            assert np.max(v) < c + 1.e-8
            b = np.exp(-y)
            # Singular values 1,b,...,b. Fourier basis labels.
            finite = c*np.sqrt(n*b*b/(1+(n-1)*b*b))
            assert 0 < finite <= c and finite > .998*c



if __name__ == '__main__':
    limited_spectrum()
    certificate()
    test_peak()
    top = witness()
    state_checks()
    print("C3-C9: 96 matrix and perturbed-state tests; 8 scalar peak checks passed.")
    print("C7: rational separation passed. s=0.3 scalar %.8f, two-level kernel %.8f."
          % (peak(.3)[1], top))
    print("C4: four replication scales converge in the selected witness.")
    print("C10: 32 bounded-range maxima and scalar replication checks passed.")
