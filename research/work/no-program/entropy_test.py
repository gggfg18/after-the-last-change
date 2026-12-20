"""Finite checks for entropy, local activity and approach to equilibrium.

All logarithms are natural.  The inequalities are tested on the complete
finite state spaces, without sampling paths.  The finite examples cannot
establish a thermodynamic limit.  Run with python -B -W error.
"""
from itertools import product
from math import comb, exp, log, tanh

import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.special import expit, logsumexp, xlogy


def near(x, y, tol=3e-11):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def log_law(score):
    return score - logsumexp(score)


def divergence(mu, log_ref):
    # Calculate from log probabilities, even if a large field makes exp
    # underflow on some states.  Zero mu contributions are exactly zero.
    return float(np.sum(xlogy(mu, mu) - mu * log_ref))


def binary(p, q):
    return float(xlogy(p, p / q) + xlogy(1-p, (1-p) / (1-q)))


def ring(n):
    # Full-support Ising weights with local fields, nearest-neighbor terms
    # and periodic boundary conditions.  Single and adjacent pair flips
    # use bounded heat-bath rates.  Their common reference law is pi.
    assert n % 2 == 0
    idx = np.arange(2**n)
    spins = 2*((idx[:, None] >> np.arange(n)) & 1)-1
    field = np.linspace(-.17, .21, n)
    pair = np.array([.11, -.14, .16, .13, -.09, .12])
    score = spins @ field + (spins * np.roll(spins, -1, axis=1)) @ pair
    lp = log_law(score)
    pi = np.exp(lp)
    q = np.zeros((len(pi), len(pi)))
    flip_cost = 0.
    for j in range(n):
        mask = 1 << j
        flip_cost = max(flip_cost, abs(lp[idx ^ mask]-lp).max())
        for bits, rate in [(mask, .7 + .05*j),
                           (mask | (1 << ((j+1) % n)), .27)]:
            q[idx, idx ^ bits] = rate * expit(lp[idx ^ bits]-lp)
    near(pi[:, None]*q, (pi[:, None]*q).T)
    q[np.diag_indices(len(q))] = -q.sum(axis=1)
    near(pi @ q, 0.)
    return spins, lp, q, flip_cost


def check_speed_and_fields():
    n = 6
    s, lp, q, cost = ring(n)
    pi = np.exp(lp)
    centered = s - pi @ s
    rng = np.random.default_rng(721)
    # F_i=sqrt(n)*sigma_i.  The matrix for the velocity bound at x is
    # sum_y q_xy (F_y-F_x)(F_y-F_x)^T/(2n).  Take its operator norm.
    delta = s[None, :, :] - s[:, None, :]
    grams = np.einsum("xy,xyi,xyj->xij", q, delta, delta)/2
    speed = np.linalg.eigvalsh(grams).max()
    site_rate = np.einsum("xy,xyi->xi", q, delta != 0).max()
    assert 0 < speed <= 4 * site_rate
    assert np.max(abs(grams[:, 0, 1])) > .1
    rows, cols = np.nonzero(np.triu(q, 1))
    propagators = [expm(dt*q) for dt in (.03, .4, 1.1)]
    for p in propagators:
        near(p.sum(axis=1), 1.)
        near(pi @ p, pi)
        assert np.min(p) > 0
    # Color classes of the six-site ring are independent conditioned on
    # the other class.  Any specified spin has conditional mass >= alpha.
    alpha = float(expit(-cost))
    c = (1-tanh(cost/2 + 1)**2)/2
    constant = max(1/(2*c), -log(alpha)/c**2)
    fields = [np.zeros(n), np.full(n, .017),
              np.array([1000., -300., 0., .01, -.125, 1.]),
              np.array([0., 0., 0., 0., 0., -500.])]
    fields += [a*rng.normal(size=n) for a in (.003, .08, .8, 4., 50.)]
    logs = [log_law(lp + centered @ lam) for lam in fields]
    laws = [np.exp(x) for x in logs]
    # Include pure configurations and mixtures not in the tilted family.
    atoms = np.eye(len(pi))
    laws += [atoms[7], (atoms[0]+atoms[-1])/2, .37*pi+.63*atoms[37]]
    for i in range(16):
        w = rng.dirichlet(np.ones(4))
        components = np.stack([atoms[rng.integers(len(pi))],
                               np.exp(logs[i % len(fields)]),
                               rng.dirichlet(np.ones(len(pi))), pi])
        laws.append(w @ components)

    tested = 0
    sizes = set()
    for mu in laws:
        near(mu.sum(), 1.)
        m = mu @ centered
        d = divergence(mu, lp) / n
        strong = np.abs(m) > c
        sizes.add(int(strong.sum()))
        for lam, lnu in zip(fields, logs):
            weak_fields = lam * (~strong)
            z = np.abs(weak_fields)
            # Pressure lower bound for small *magnetization deviations*.
            # The corresponding fields themselves can be arbitrarily large.
            minorant = np.where(z <= 1, .5*z*z, z-.5)
            weak_psi = logsumexp(lp + centered @ weak_fields)
            assert weak_psi >= c*minorant.sum() - 2e-11
            assert weak_fields @ m - weak_psi <= (m[~strong] @ m[~strong])/(2*c)+2e-11
            # Condition the remaining spins to have the signs of their
            # fields.  The probability costs at most -log(alpha) per site.
            psi = logsumexp(lp + centered @ lam)
            extra = (abs(lam) - lam*(pi @ s))[strong].sum()
            assert psi >= weak_psi + extra + strong.sum()*log(alpha)-2e-11
            residual = divergence(mu, lnu)/n
            near(d-residual, (lam @ m-psi)/n)
            assert d <= residual + constant*(m @ m)/n + 2e-11
            tested += 1

        p0 = mu
        for dt, matrix in zip((.03, .4, 1.1), propagators):
            p1 = p0 @ matrix
            drop = (divergence(p0, lp)-divergence(p1, lp))/n
            jump = (p1-p0) @ centered
            assert jump @ jump/n <= speed*dt*drop + 2e-11
            # At a strictly positive date the edge flux identity needs no
            # convention for one-sided log singularities of the initial law.
            a = p1[rows] * q[rows, cols]
            b = p1[cols] * q[cols, rows]
            production = (a-b) @ (np.log(a)-np.log(b))/n
            derivative = p1 @ q
            near(production, -derivative @ (np.log(p1)-lp)/n)
            velocity = derivative @ centered
            assert velocity @ velocity/n <= speed*production + 2e-11
            p0 = p1
    assert {0, n}.issubset(sizes) and len(sizes) > 2
    print("Ising n=6: %d field/law pairs, %d time steps; B=%.8f, c=%.8f."
          % (tested, 3*len(laws), speed, c))


def sharp_speed():
    # Independent unbiased spins with rate r.  An initially polarized
    # product stays product.  m(t)=m(0)e^(-2rt), B=2r and the ratio
    # |m'|^2/[B(-d')] = m/atanh(m) tends to one.
    r = .75
    ratios = []
    for m in (.8, .1, .01, .001):
        dprime = -2*r*m*np.arctanh(m)
        ratio = (2*r*m)**2 / (2*r*(-dprime))
        near(ratio, m/np.arctanh(m))
        ratios.append(ratio)
    assert np.all(np.diff(ratios)>0) and .999999 < ratios[-1] <= 1
    # Without the relative entropy residual no bound from one-site
    # means is possible.  A mixture of all-plus and all-minus has
    # equilibrium means but a macroscopic entropy deficit.
    n = 6
    mu = np.zeros(2**n)
    mu[0] = mu[-1] = .5
    near(divergence(mu, np.full(len(mu), -n*log(2))), (n-1)*log(2))
    # KP04 with exponent two.  Use u=x*exp(-t/2) to evaluate the cost
    # integral without subtracting two nearly equal entropies.
    factors = []
    for x in (.5, .05, .005, .0005):
        ell = 1-2*log(x)
        scaled = quad(lambda t: exp(-t)*(1-x*x*exp(-t))*(ell+t)**2,
                      0., np.inf, epsabs=1e-11, epsrel=1e-12)[0]
        near(scaled, ell**2+2*ell+2 - x*x*(.5*ell**2+.5*ell+.25))
        factors.append(scaled/(4*r))
    assert np.all(np.diff(factors)>0)
    print("Speed ratio %.9f at m=.001; KP04 d/x^2 lower bounds %.6f to %.6f."
          % (ratios[-1], factors[0], factors[-1]))


def check_activity():
    # Three labels per block: 0 inert, +/- exchange at rate r.  A product
    # with active mass theta saturates the lower-tail entropy cost of
    # reducing mean activity.  Arbitrary mixtures need not be products.
    n = 5
    table = np.array(list(product((0, 1, -1), repeat=n)))
    count = (table != 0).sum(axis=1)
    grid = np.arange(n+1)
    r, a = .8, .54
    def law(theta):
        return np.prod(np.where(table == 0, 1-theta, theta/2), axis=1)
    pi = law(a)
    lp = np.log(pi)
    laws = []
    for theta in (0., .01, .2, a, .85, 1.):
        mu = law(theta)
        near(divergence(mu, lp), n*binary(theta, a))
        near(mu @ count, n*theta)
        laws.append(mu)
    rng = np.random.default_rng(722)
    for _ in range(20):
        base = np.eye(len(pi))[rng.integers(len(pi), size=4)]
        laws.append(rng.dirichlet(np.ones(6)) @ np.vstack([base, pi, law(.1)]))
    # Conditional on C, the count of endpoint changes is binomial even
    # when the locations of the active blocks were correlated initially.
    tested = 0
    for tau in (.1, .9, 4.):
        flip = -.5*np.expm1(-2*r*tau)
        assert flip >= exp(-r*tau)*min(1., r*tau)
        trans = np.array([[comb(i,j)*flip**j*(1-flip)**(i-j) if j<=i else 0.
                           for j in grid] for i in grid])
        near(trans.sum(axis=1), 1.)
        eq_counts = np.bincount(count, pi, minlength=n+1)
        near(eq_counts @ trans, [comb(n,j)*(a*flip)**j*(1-a*flip)**(n-j)
                                 for j in grid])
        quiet = np.exp(-r*tau*grid)
        cost = -log(1-a*(1-exp(-r*tau)))
        near(eq_counts @ quiet, exp(-n*cost))
        for mu in laws:
            h = divergence(mu, lp)
            hist = np.bincount(count, mu, minlength=n+1)
            theta = min(1., hist @ grid/n)
            assert n*binary(theta, a) <= h + 1e-11
            diff = hist @ trans
            near(diff @ grid, n*theta*flip)
            # Conditional on the active set the holding times in
            # consecutive disjoint windows are generated by the same
            # independent Poisson clocks.  Their no-jump events mix
            # through that common set.  Do not multiply marginals.
            for k in (1, 2, 4, 20):
                prob = hist @ (1-(1-quiet)**k)
                exponent = n*cost-log(k)
                if exponent > 0:
                    assert prob*exponent <= h+log(2)+1e-11
                    tested += 1
    print("Activity: %d laws on 3^5 states, %d entropy/window checks; "
          "frozen-state cost per block %.9f." % (len(laws), tested, -log(1-a)))


if __name__ == "__main__":
    check_speed_and_fields()
    sharp_speed()
    check_activity()
