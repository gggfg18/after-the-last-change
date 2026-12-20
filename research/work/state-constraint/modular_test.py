"""Finite checks for modular directions and the worst-case number of waits.

Run python -B -W error modular_test.py. Only NumPy is required. These finite
tests do not replace measurability or the proof over all faithful states.
"""
from itertools import combinations

import numpy as np


TOL = 1e-10


def direction_checks():
    # Equal product weights force an assigned generator to be scalar there.
    # Solve for the two independently positive speeds of the factor rays.
    def equations(p, q, h, k):
        w = np.outer(p, q).ravel()
        a = np.repeat(h, len(q))
        b = np.tile(k, len(p))
        return np.array([(a[i] - a[j], b[i] - b[j])
                         for i, j in combinations(range(len(w)), 2)
                         if w[i] == w[j]])

    p = np.array([1, 2, 4, 5, 20])
    q = np.array([1, 2, 2, 4, 10])
    logp, logq = np.log(p / p.sum()), np.log(q / q.sum())
    for sign in (1, -1):
        h, k = sign * 3 * logp + 7, sign * 5 * logq - 2
        eq = equations(p, q, h, k)
        assert np.linalg.matrix_rank(eq, tol=TOL) == 1
        assert np.max(np.abs(eq @ [5, 3])) < TOL
        # Opposite orientations cannot be matched by positive factors.
        opp = equations(p, q, h, -k)
        assert np.max(np.abs(opp @ [5, -3])) < TOL
        assert np.linalg.matrix_rank(opp, tol=TOL) == 1
    assert np.linalg.matrix_rank(equations(p, q, p, q), tol=TOL) == 2
    assert not np.any(equations(p, q, 0 * p, 0 * q))

    # The anchored comparison uses the four weights 1, exp(u), exp(x),
    # exp(x+y). Test the resulting homogeneous linear constraints on a
    # rational grid of log ratios, with u=1 and no common speed fixed.
    grid = np.arange(-8, 9)
    basis = dict(zip(grid, np.eye(len(grid))))
    eq = np.array([basis[i] + basis[j] - basis[i+j]
                   for i in grid for j in grid if i+j in basis])
    assert np.linalg.matrix_rank(eq, tol=TOL) == len(grid) - 1
    solution = np.linalg.lstsq(np.vstack((eq, basis[4])),
                               np.r_[np.zeros(len(eq)), 1.], rcond=None)[0]
    assert np.max(np.abs(solution - grid / 4)) < TOL
    print("Direction: both common signs and zero pass. Mixed signs and K=rho fail.")
    print("Anchored grid: 17 ratios, nullity 1 before normalization, f(x)=x.")

    # A single spectrum and all its powers need not select the log direction.
    # For weights 1,2,3 the powers of 2 and 3 determine the exact type.
    # However h=(0,1,2) changes by 276 under a nearly invariant permutation.
    p = np.array([1., 2., 3.]) / 6
    a, b = 1054, 665
    z = np.array([b-a, a, -b])
    n, delta = float(a)**8, float(a)**(-3)
    assert z.sum() == 0 and np.all(p > delta + abs(z)/n)
    # On |m_i/n-p_i| <= delta, bound each factorial ratio in
    # M(m+z)/M(m) = product m_i!/(m_i+z_i)! from below. The total
    # exceptional probability is at most 1/(n delta^2) by Chebyshev.
    log_bound = -z @ np.log(p + np.sign(z)*(delta + abs(z)/n))
    matched = (1 - 1/(n*delta**2)) * np.exp(min(0., log_bound))
    tv_upper = 1 - matched * np.exp(min(0., z @ np.log(p)))
    assert matched > 0.999999 and tv_upper < 4.5e-5
    assert abs(z @ [0, 1, 2]) == 276
    print("Single spectrum: matched mass >0.999999, TV <0.000045, |delta H|=276.")


def span(initial, maps):
    """Smallest real invariant column space, in orthonormal coordinates."""
    def orth(a):
        u, s, _ = np.linalg.svd(a, full_matrices=False)
        return u[:, s > TOL]

    q = orth(initial)
    while q.shape[1]:
        extended = orth(np.hstack([q] + [m @ q for m in maps]))
        if extended.shape[1] == q.shape[1]:
            break
        q = extended
    return q


def check_instruments(weights):
    probabilities = np.array(weights) / sum(weights)
    logp = np.log(probabilities)
    rho = np.diag(probabilities)
    d = len(weights)
    identity = np.eye(d)
    basis = [np.diag(row) for row in identity]
    pairs = []
    for i, j in combinations(range(d), 2):
        e = np.outer(identity[i], identity[j])
        x, y = e + e.T, 1j * (e.T - e)
        basis.extend((x / np.sqrt(2), y / np.sqrt(2)))
        if weights[i] != weights[j]:
            pairs.append((x, y, logp[j] - logp[i]))
    basis = np.array(basis)
    r = len(pairs)
    mult = np.unique(weights, return_counts=True)[1]
    assert 2 * r == d*d - mult @ mult

    def vector(a):
        v = np.einsum('kij,ji->k', basis, a)
        assert np.max(np.abs(v.imag)) < TOL
        return v.real[:, None]

    def matrix(f):
        return np.hstack([vector(f(b)) for b in basis])

    def wait(t, a):
        u = np.exp(1j * t * logp)
        return (u[:, None] * a) * u.conj()[None, :]

    gen = matrix(lambda a: 1j * (logp[:, None] - logp[None, :]) * a)
    assert np.linalg.norm(gen + gen.T) < TOL
    assert np.linalg.matrix_rank(gen, tol=TOL) == 2 * r
    state, trace = vector(rho), vector(identity)

    def verify(instrument):
        # Test Choi positivity for each public branch, then the whole channel.
        total = np.zeros((d*d, d*d))
        for branch in instrument:
            choi = np.block([[branch(np.outer(i, j)) for j in identity]
                             for i in identity])
            assert np.max(np.abs(choi - choi.conj().T)) < TOL
            assert np.linalg.eigvalsh(choi).min() > -TOL
            total += matrix(branch)
        assert np.linalg.norm(trace.T @ total - trace.T) < TOL
        assert np.linalg.norm(total @ state - state) < TOL

    def visibility(branches):
        maps = [matrix(f) for f in branches]
        effects = span(trace, [m.T for m in maps])
        reach = span(state, maps)
        dimensions, first = [], None
        prev = 0
        for j in range(r + 1):
            # D_j = span of all (sigma_t - I) R_j via the skew generator.
            diff = span(gen @ reach, [gen])
            rank = diff.shape[1]
            assert prev <= rank <= 2 * r and rank % 2 == 0
            if np.linalg.norm(effects.T @ diff) > TOL and first is None:
                first = j + 1
            if rank == prev:
                assert np.linalg.norm(diff - reach @ (reach.T @ diff)) < TOL
                break
            dimensions.append(rank)
            prev = rank
            reach = span(np.hstack((reach, diff)), maps)
        else:
            raise AssertionError("D_j failed to stabilize within the bound")
        assert first is None or first <= r

        # Independent comparison on a doubled state. Execute every branch in
        # both copies but insert waits only in the first. Test trace equality
        # over the full invariant span, without imposing a wait-count limit.
        z = np.zeros_like(gen)
        both = [np.block([[m, z], [z, m]]) for m in maps]
        both.append(np.block([[gen, z], [z, z]]))
        full = span(np.vstack((state, state)), both)
        visible = np.linalg.norm(np.hstack((trace.T, -trace.T)) @ full) > TOL
        assert visible == (first is not None)
        return dimensions, first

    # Exact individual conservation with unrestricted repetition.
    diagonal = [lambda a, p=p: p @ a @ p for p in basis[:d]]
    verify(diagonal)
    assert visibility(diagonal) == ([], None)
    if r == 0:
        print(f"weights={weights} r=0, generator zero, no visible wait.")
        return

    eps = 0.75 * probabilities.min()
    start = [lambda a, s=s: np.trace(a) * (rho + s*eps*pairs[0][0]) / 2
             for s in (1, -1)]
    relays = [lambda a, y=y, x=x: np.trace(a)*rho + eps*np.trace(y @ a)*x
              for (_, y, _), (x, _, _) in zip(pairs, pairs[1:])]
    finish = [lambda a, s=s: np.trace((identity + s*pairs[-1][1]) @ a)*rho / 2
              for s in (1, -1)]
    for inst in [start, finish] + [[relay] for relay in relays]:
        verify(inst)
    expected = list(range(2, 2*r + 1, 2))
    # Even full mode reachability is insufficient without a final effect.
    assert visibility(start + relays) == (expected, None)
    ranks, first = visibility(start + relays + finish)
    assert ranks == expected and first == r

    def signal(angles):
        a = start[0](rho)
        for j, angle in enumerate(angles):
            a = wait(angle / pairs[j][2], a)
            if j < r-1:
                a = relays[j](a)
        p = np.trace(finish[0](a)) / np.trace(start[0](rho))
        pred = (1 + (2*eps)**r * np.prod(np.sin(angles))) / 2
        assert abs(p - pred) < TOL
        return p.real

    angles = np.full(r, np.pi/2)
    contrast = 2 * signal(angles) - 1
    assert contrast > TOL
    signal(np.linspace(0.7, 2.1, r))
    for j in range(r):
        skipped = angles.copy()
        skipped[j] = 0
        assert abs(signal(skipped) - 0.5) < TOL
    print(f"weights={weights} r={r}, dim(D)={ranks}, first={first}, "
          f"contrast={contrast:.8g}, no readout -> blind.")


if __name__ == "__main__":
    direction_checks()
    for case in [(1, 1, 1), (1, 2), (1, 2, 4), (1, 1, 2, 2),
                 (1, 2, 2, 4), (1, 2, 3, 4)]:
        check_instruments(case)
    print("Choi, trace, equilibrium and doubled-space checks passed.")
