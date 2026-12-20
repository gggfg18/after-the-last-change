"""Independent finite checks for quiet.md. Run with Python, NumPy and SciPy."""
import math
import numpy as np
from numpy.polynomial import Polynomial, Chebyshev
from scipy.optimize import brentq, root, linprog

pi = math.pi
fac = math.factorial


def monic(m):
    if m % 2:
        p = Chebyshev.basis(m).convert(kind=Polynomial)
    else:
        c = math.cos(pi/m)
        p = Chebyshev.basis(m//2).convert(kind=Polynomial)(Polynomial([-c, 0, 1+c]))
    k = 2.**(1-m) * (1 if m % 2 else math.cos(pi/(2*m))**(-m))
    assert abs(p.coef[-1] * k - 1) < 1e-12 and abs(p(0)) < 2e-12
    return k, p*k


def inverse_products(x):
    return 1/np.prod(np.abs(x[:, None]-x[None, :])+np.eye(len(x)), axis=1)


def levels(m, frac=0.46):
    b = (m+frac)*pi/2
    c = math.tan((m+1)*pi/2-b)/b
    a = np.arange(m+2)-(m+1)/2
    x = np.array([brentq(lambda u: u+math.atan(c*u)-v*pi, -b-1, b+1,
                         xtol=1e-14) for v in a])
    w = np.hypot(1, c*x)*inverse_products(x)
    return x, w/w.sum(), c/(w.sum()*fac(m))


def moment(x, j):
    return x**j * np.cos(x+j*pi/2)


def derivative(x, j):
    return -x**j*np.sin(x+j*pi/2)+(j*x**(j-1)*np.cos(x+j*pi/2) if j else 0.)


def amplitudes(x, p, dates):
    return np.abs(np.exp(-1j*np.outer(dates, x))@p)


# C2-C5. Reconstruct the optimal lattice distribution by interpolation,
# then check a dense grid containing all alternation points.
for m in range(1, 11):
    k, Q = monic(m)
    for h in (0.06, 0.35, 0.5):
        sh = math.sin(pi*h/2)
        freq = np.arange(m+1)*pi
        a = Chebyshev.interpolate(lambda z: Q(z/sh)/Q(1/sh), m).coef
        weights = np.array([a[abs(2*j-m)]*(1.0 if 2*j == m else 0.5)
                            for j in range(m+1)])
        assert min(weights) > -1e-11 and abs(weights.sum()-1) < 1e-11
        assert abs(weights@np.cos(freq)) < 1e-11
        vals = amplitudes(freq, weights, 1+h*np.linspace(-1, 1, 1201))
        assert abs(max(vals)-k/Q(1/sh)) < 3e-11
print("C2-C5: 30 lattice reconstructions, exact blank and window maxima checked.")

# C6-C7. Reconstruct the dual polynomial independently from the values and
# derivatives at contact points, then test positivity and the primal LP.
for m in range(1, 9):
    for frac in (0.21, 0.46, 0.81):
        x, p, A = levels(m, frac)
        b = x[-1]
        z = x[x >= -1e-10]
        w = z[1:-1] if m % 2 else z[:-1]
        assert len(z)+len(w) == m+1
        target = np.r_[np.ones(len(z)), np.zeros(len(w))]
        matrix = np.stack([np.r_[moment(z, j), derivative(w, j)] / b**j
                           for j in range(m+1)], axis=1)
        dual = np.linalg.solve(matrix, target)
        assert abs(abs(b**m/dual[-1])/fac(m)/A-1) < 2e-8
        for j in range(m):
            assert abs(p@((-1j*x/b)**j*np.exp(-1j*x))) < 2e-13
        assert abs(abs(p@moment(x, m))/fac(m)/A-1) < 1e-9
        grid = np.sort(np.r_[np.linspace(0, b, 3001), z])
        mat = np.array([moment(grid, j)/b**j for j in range(m+1)])
        assert np.min(dual@mat) >= 1-1e-8
        if m <= 5:
            lp = linprog(np.sign(dual[-1])*mat[-1],
                         A_eq=np.vstack([np.ones_like(grid), mat[:-1]]),
                         b_eq=np.r_[1., np.zeros(m)], method="highs")
            assert lp.success and abs(lp.fun*abs(dual[-1])-1) < 3e-5
print("C6-C7: 24 dual polynomials and 15 independent linear programs checked.")


# C8. Move the positive interior nodes and weights while keeping the width fixed.
for m in range(1, 6):
    x, p, A = levels(m)
    k, Q = monic(m)
    z = x[x >= -1e-10]
    u = p[x >= -1e-10]*np.where(z < 1e-10, 1., 2.)
    j0 = m % 2
    theta = np.r_[u[:-1], z[j0:-1]]
    g = p@moment(x, m)/fac(m)
    def unpack(par):
        weights = np.r_[par[:len(u)-1], 1-par[:len(u)-1].sum()]
        nodes = np.r_[z[:j0], par[len(u)-1:], z[-1]]
        return nodes, weights
    def system(par):
        nodes, wts = unpack(par)
        return [(wts@moment(nodes, j)-fac(j)*Q.coef[j]*h**(m-j)*g)/z[-1]**j
                for j in range(m)]
    for h in (.04, .02, .01, .005, .0025):
        sol = root(system, theta, tol=1e-11)
        assert max(abs(np.array(system(sol.x)))) < 1e-12
        nodes, wts = unpack(sol.x)
        assert np.all(np.diff(nodes) > 0) and min(wts) > 0
        ugrid = np.linspace(-1, 1, 4001)
        dates = 1+h*ugrid
        vals = np.cos(np.outer(dates, nodes))@wts
        # Evaluate at the imposed lower moments to avoid cancellation at h**m.
        coeff = [g*Q.coef[j] for j in range(m)]
        coeff += [h**(j-m)*(wts@moment(nodes, j))/fac(j) for j in range(m, m+16)]
        scaled = Polynomial(coeff)(ugrid)
        assert max(abs(vals-h**m*scaled)) < 2e-12
        ratio = np.max(abs(scaled))/(k*A)
        assert abs(ratio-1) < (0.99 if h == .04 else previous)
        previous = abs(ratio-1)
    assert abs(ratio-1) < .07
    print("C8: m=%d predicted amplitude coefficient %.8f, h=.0025 ratio %.6f" %
          (m, k*A, ratio))

# C9-C11. Mixed state with a stationary spectator. Auxiliary density
# uses one blank label and all components orthogonal to the input.
for m in range(2, 7):
    freq = np.arange(m+1)*pi
    weights = np.array([math.comb(m, j)/2**m for j in range(m+1)])
    ket = np.sqrt(weights)
    ground = np.eye(m+1)[:, 0]
    v = ground-ket
    R = np.eye(m+1) - 2*np.outer(v, v)/(v@v)
    aux = np.diag([0.3, 0.6, 0.1])
    def state(s):
        u = R@(ket*np.exp(-1j*freq*s))
        return np.kron(np.outer(u, u.conj()), aux)
    def discard_record(a):
        out = a.copy()
        out[:3, 3:] = out[3:, :3] = 0
        return out
    h = .0001
    speed = pi*math.sqrt(m)/2
    a, b = state(1+h), state(1-h)
    for delta in (a-b, discard_record(a-b)):
        assert abs(np.linalg.svd(delta, compute_uv=False).sum()/(4*h)-speed) < 3e-6
    assert abs(np.trace(a[:3, :3])-math.sin(pi*h/2)**(2*m)) < 1e-12

for m in range(3, 6):
    x = np.array([0., 1., 2., 3., 10**4, 10**9+1][:m+1])
    w = inverse_products(x)
    w /= w.sum()
    var = w@((x-w@x)**2)
    assert .75-1e-11 <= var < .751
    print("C9-C11: m=%d, variance in pi^2 units %.8f" % (m, var))

# C11. Dimension-independent finite-window inequality and the four-level example.
h = .01
n = math.ceil(1/(2*h))
sine = math.sin(pi*h/2)
q = sine**6/(4-3*sine**2)**2
bound = .5/n-math.sqrt(q)-q/2
assert q < 1e-12 and bound > .00999903
for qtest in np.linspace(0., 1., 41):
    phi = np.sqrt([1-qtest, qtest])
    delta = np.outer(phi, phi)-np.diag([1-qtest, 0.])
    assert abs(np.linalg.svd(delta, compute_uv=False).sum() -
               math.sqrt(4*qtest-3*qtest**2)) < 1e-13
print("C11: four levels, one percent window. Error %.10e, reset distance >= %.10f" %
      (q, bound))
