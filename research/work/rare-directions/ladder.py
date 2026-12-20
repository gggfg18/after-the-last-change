"""Numerical checks of the finite examples and inequalities in ladder.md.

Run with python -B -W error ladder.py. No randomness, files or network.
The tests do not replace the asymptotic proofs.
"""
from math import ceil, exp, expm1, log, log1p
import numpy as np
from scipy.linalg import expm
from scipy.special import logsumexp
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply
from scipy.stats import poisson


def ctmc_stopped(n, K, p):
    """Actual-jump recursion as a sparse generator on count x position.

    At count n the numerical chain is absorbed so that its final distribution
    gives the position at the n-th real jump. The physical protocol never stops.
    """
    d = K + 1
    size = (n + 1) * d
    rows, cols, rates = [], [], []
    for count in range(n):
        for i in range(d):
            source = count*d + i
            for step, rate in ((1, p), (-1, 1-p)):
                if 0 <= i + step <= K:
                    target = source + d + step
                    rows.extend([target, source])
                    cols.extend([source, source])
                    rates.extend([rate, -rate])
    Q = coo_matrix((rates, (rows, cols)), shape=(size, size)).tocsr()
    initial = np.zeros(size)
    initial[0] = 1
    answer = expm_multiply(2*n * Q, initial)
    np.testing.assert_allclose(answer.sum(), 1, atol=5e-13)
    return answer.reshape(n + 1, d)


def uniformized(n, K, p):
    """Independent proposal-count DP. Rejected boundary attempts are unscored."""
    mu = 2 * n
    cutoff = int(poisson.isf(1e-15, mu)) + 5
    weights = poisson.pmf(np.arange(cutoff+1), mu)
    state = np.zeros((n + 1, K + 1))
    state[0, 0] = 1
    answer = np.zeros_like(state)
    for weight in weights:
        answer += weight * state
        nxt = np.zeros_like(state)
        nxt[n, :] = state[n, :]
        nxt[1:, 1:] += p * state[:-1, :-1]
        nxt[1:, :-1] += (1-p) * state[:-1, 1:]
        nxt[:-1, 0] += (1-p) * state[:-1, 0]
        nxt[:-1, -1] += p * state[:-1, -1]
        state = nxt
    assert poisson.sf(cutoff, mu) < 1e-14
    return answer


def check_finite_path():
    print("L2-L5  sample distributions with time limit 2n (no asymptotic inference)")
    print(" n   K       p     Pr(accepted | at 0)       ln B       ln T")
    for n, K, rho, target in [(10, 7, 3, 4), (20, 13, 4, 10),
                               (40, 28, 3, 12), (24, 24, 120, 24)]:
        p, q = rho/(1+rho), 1/(1+rho)
        ctmc = ctmc_stopped(n, K, p)
        dp = uniformized(n, K, p)
        np.testing.assert_allclose(ctmc, dp, rtol=2e-10, atol=4e-14)
        accepted = dp[-1, target:].sum()
        assert accepted > 0
        if target == n:
            assert accepted <= p**(n-1) + 1e-14
            # Given all right, the first jump has rate p, then all rates are 1.
            assert accepted >= p**(n-1) * poisson.sf(n-1, 2*n*p) - 1e-13

        r = 0.7
        gamma = 0.15
        weights = float(rho) ** np.arange(K + 1)
        mass = (1-r) * weights / weights.sum()
        a = mass[0]
        np.testing.assert_allclose(mass[:-1]*p, mass[1:]*q, rtol=1e-13)
        gate = expm(np.array([[-a, a], [r, -r]]))
        h = -a * expm1(-r-a) / (r+a)
        np.testing.assert_allclose(gate[0, 1], h, rtol=1e-12, atol=0)
        assert h >= a / 2
        M = ceil(2*log(1/gamma)/a)
        assert exp(M * log1p(-h)) <= gamma
        B = M*2*n * 2*q*(1-r-a)
        rate = np.ones_like(mass)
        rate[[0, -1]] = p, q
        np.testing.assert_allclose(B, M*2*n*(mass @ rate), rtol=1e-13)
        T = M*(1+2*n)
        assert B < T
        print(f"{n:2d}  {K:2d}  {p:7.4f}     {accepted:18.10f}   {log(B):8.4f}   {log(T):8.4f}")


def check_transfer():
    """(L6)-(L7) using small explicit groups for exact matrix checks."""
    r = 0.8
    share = (1-r)/3
    cases = 0
    for K in (5, 8, 14):
        for rho in (1.2, 2.0, 8.0):
            C = 2*rho/(rho-1)
            weights = rho ** np.arange(K + 1)
            G = C * weights[-1]
            next_scale = (1-r)/(12*weights.sum())
            source = weights * (next_scale/G)
            goal = weights * next_scale
            for n in (2, 35, 500):
                xi = (n+1.0)**-3
                for s in range(3):
                    old = source[s::3]
                    U = old.sum()
                    assert U <= next_scale/2
                    prepared = goal[s::3].copy()
                    prepared[0] -= (1-xi)*U
                    assert np.all(prepared > 0)
                    aux = share - U - prepared.sum()
                    assert aux > 0
                    np.testing.assert_allclose(
                        aux + xi*U + goal[s::3].sum(), share, rtol=1e-14)
                    before = np.r_[old, prepared[0]]
                    after = np.r_[xi*old, goal[s]]
                    np.testing.assert_allclose(before.sum(), after.sum(), rtol=2e-14, atol=0)
                    pi = after / after.sum()
                    projector = np.tile(pi, (len(pi), 1))
                    gen = projector - np.eye(len(pi))
                    np.testing.assert_allclose(pi @ gen, 0, atol=1e-14)
                    assert np.max(-gen.diagonal()) <= 1
                    P = expm(3*log(n+1)*gen)
                    np.testing.assert_allclose(P, projector - xi*gen, atol=2e-14)
                    # Worst starting state, not just a stationary average.
                    assert P[:, :-1].sum(axis=1).max() <= 2*xi + 1e-14
                    cases += 1
    print(f"L6-L7  {cases} mass, rate and conditional transfer checks passed")


def check_exponents():
    """Evaluate (L8) without forming rho**K, which can be enormous."""
    print("L8    delta    eta           K         upper exponent   J(delta)")
    for delta in (0.2, 0.5, 0.85):
        J = delta * log((1+delta)/(1-delta))
        prev = float("inf")
        for eta in (0.012, 0.003, 0.00075):
            assert eta < min(0.1, (1-delta)/6)
            m = ceil(1024/eta**3)
            v = delta + 4*eta
            K = ceil((v+eta)*m) + 2
            rho = (1+v)/(1-v)
            assert 128/(eta**2*m) <= eta/8 * (1+1e-14)
            assert (1-eta/4)**2 * (1+eta) > 1
            assert (1-eta/4)*(v-eta/8) - eta/(2*m) >= v-eta
            assert 1+(v-eta-(1+eta/4))*(1+eta) > delta
            upper = (1+eta)*(K*log(rho) + log(2*rho/(rho-1))) / m
            assert J < upper < prev
            prev = upper
            print(f"     {delta:6.2f}  {eta:8.5f}  {K:14d}   {upper:14.8f}  {J:10.8f}")


def ln_geom(n, rho):
    """Log of 1 + rho + ... + rho**(n-1), even for extreme scales."""
    return (n-1)*np.log(rho) + np.log1p(-np.exp(-n*np.log(rho))) - np.log1p(-1/rho)


def check_endpoint():
    print("L9-L12  ln B minus (n-1)*ln(n/K*), plus separate time check")
    print("   p*       n      lower    gated upper   multiple paths   autonomous    ln T_multi - n ln(n/K*)")
    for target in (0.25, 0.80, 0.95):
        K = -log(target)
        for n in (512, 2048, 8192):
            base = (n-1)*log(n/K)
            r = 1 - 1/n
            lam = log(n/K)
            # (L10) matching good/bad coefficients, then the finite bound.
            assert abs(expm1(lam)*exp(-lam) + expm1(-lam)) < 1e-13
            penalty = expm1(lam)*(K - n*log1p(exp(-lam)))
            assert 0 <= penalty <= K/2 + 1e-11
            lower = base - penalty - K

            # One gated path, upper bound on ceil(2n W_n ln n) by twice its argument.
            rho = n/(K - 4/n)
            ln_M_hi = log(4*n*log(n)) + ln_geom(n+1, rho)
            ln_B_hi = ln_M_hi + log(4/(1+rho))
            ln_T_hi = ln_M_hi + log(1+2*n)
            gate_prob = r*r*target*exp(4/n)*poisson.sf(n-1, 2*n*rho/(1+rho))
            assert gate_prob > target and lower <= ln_B_hi <= ln_T_hi

            # (L12) multiple finite paths, log mass and log cost computed separately.
            j = np.arange(ceil(2*np.log2(n)), dtype=float)
            rho_j = n/(K + (j-4)/n)
            ln_d = -j/(8*K)
            ln_d -= logsumexp(ln_d)
            ln_sum = ln_geom(n, rho_j)
            ln_a = ln_d - log(n) - np.logaddexp(ln_sum, (n-1)*np.log(rho_j))
            assert np.all(rho_j >= 2)
            assert np.all(ln_a <= -log(n))
            ln_B_multi = log(24) + logsumexp(ln_sum)
            ln_T_multi = log(48) + logsumexp(-ln_a)
            multi_prob = target*exp(4/n)*(1-3/n-1/n**2)*poisson.sf(n-1, 6*n)
            assert multi_prob > target and lower <= ln_B_multi <= ln_T_multi
            # The first entrance calculation multiplied by the gate mass a.
            assert 8*r + 4/n <= 12

            # Autonomous all-jumps-counted chain.
            rho = n/(K - 5/n)
            q = 1/(1+rho)
            ln_k = log(q/r) - log(n) - ln_geom(n, rho)
            ln_T_auto = np.logaddexp(log(2*log(n))-ln_k, log(2*n))
            ln_B_auto = ln_T_auto + log(2*q/n)
            auto_prob = r*(1-1/n**2)*target*exp(5/n)*poisson.sf(n-2, 2*n)
            assert auto_prob > target and lower <= ln_B_auto <= ln_T_auto
            print(f"{target:6.2f} {n:7d} {lower-base:10.5f} {ln_B_hi-base:13.5f} "
                  f"{ln_B_multi-base:15.5f} {ln_B_auto-base:12.5f} {ln_T_multi-base-lam:16.5f}")


def check_autonomous():
    for n, rho in ((8, 2.0), (14, 9.0), (18, 15.0)):
        q = 1/(1+rho)
        r = 1 - 1/n
        weights = rho**np.arange(n)
        masses = np.r_[r, weights/(n*weights.sum())]
        k = q*masses[1]/r
        Q = np.diag(np.r_[k, np.full(n-1, 1-q)], 1) + np.diag(np.full(n, q), -1)
        exits = Q.sum(axis=1)
        assert np.all(exits <= 1)
        np.testing.assert_allclose(masses @ exits, 2*q/n, rtol=1e-13)
        flows = masses[:, None]*Q
        np.testing.assert_allclose(flows, flows.T, rtol=1e-13, atol=0)
    print("Autonomous detailed balance and total-rate checks passed")


def check_group_reuse():
    """(L13), small explicit atoms. Check the entrance from every source group.

    Each atom gets a single fixed mass and phase even when its role changes.
    The probability check counts only initial cohorts that begin their first
    counted jump with their own gate open. Other trajectories are still costed.
    """
    n = 12
    K = 3.0
    L = ceil(2*np.log2(n))
    mass = np.exp2(-np.arange(1, L+2, dtype=float))
    mass[-1] = mass[-2]
    g = mass/3
    d = np.exp(-np.arange(L)/(8*K))
    d /= d.sum()
    levels = np.arange(n+1)
    groups = [(np.arange(3), np.full(3, g[0]))]
    paths = {}
    for i in range(L):
        phase, atom = [], []
        for j in range(L):
            rho = n/(K+(i+j-6)/n)
            assert rho >= 2
            weights = rho**np.minimum(levels, n-1)
            path = (g[i+1]*d[j]/weights.sum()) * weights
            paths[i, j] = (rho, path)
            for s in range(3):
                phase.extend((s+levels) % 3)
                atom.extend(path)
        groups.append((np.asarray(phase), np.asarray(atom)))
    np.testing.assert_allclose(sum(a.sum() for _, a in groups), 1, atol=1e-14)
    assert sum(len(a) for _, a in groups) == 3+3*L**2*(n+1)
    for i, (phase, atom) in enumerate(groups):
        np.testing.assert_allclose(np.bincount(phase, weights=atom), g[i], rtol=1e-13)

    success, B, T = 0.0, 0.0, 0.0
    for i in reversed(range(L)):
        phase, atom = groups[i]  # same stationary masses as in the previous role
        remaining, weighted = 1.0, []
        for j in range(L):
            rho, path = paths[i, j]
            a = path[0]
            alpha = a/(4*g[i])
            for s in range(3):
                source = atom[phase == s]
                back = source/(4*g[i])
                np.testing.assert_allclose(back.sum(), 0.25, rtol=1e-13)
                np.testing.assert_allclose(source*alpha, a*back, atol=0, rtol=1e-13)
            flows = path[:-1]/4
            exits = (np.r_[a/4, flows] + np.r_[flows, 0.0])/path
            assert max(np.max(exits), alpha) <= 1
            assert np.min(exits[1:-1]) >= 0.25
            t = 24*g[i]/a
            assert t >= 24*n
            # Two transient states (waiting, bottom), absorption at the first
            # count. Use exact eigenvalues to avoid exponentiating stiff matrices.
            fast = (alpha + 0.5 + np.sqrt(alpha**2 + 0.25))/2
            slow = alpha/(4*fast)
            e1, e2 = exp(-slow*t), exp(-fast*t)
            still = (fast*e1 - slow*e2)/(fast-slow)
            bottom = alpha*(e1-e2)/(fast-slow)
            assert 0 <= bottom <= a/g[i] and bottom <= still <= 0.5
            weighted.append(remaining*(1-still))
            remaining *= still-bottom
            success += (mass[i]*weighted[-1]*(rho/(1+rho))**(n-1)
                        * poisson.sf(n-2, t/4))
            T += 2*t
            B += 2*t * 3 * 2 * flows.sum()
        assert sum(weighted) >= 1 - 2.0**(-L) - 2.0**(-(n-1))
        assert np.dot(weighted, np.arange(L)) <= 1
    assert success >= exp(-K) and B <= T
    print(f"L13   checked {3+3*L**2*(n+1)} atoms, {L**2} rounds, "
          f"success >= {success:.6g}, target={exp(-K):.6g}")

    print("L13   p*      n      ln B - base    ln T - base    base=(n-1)ln(n/K*)")
    for target in (0.25, 0.8, 0.95):
        K = -log(target)
        for n in (512, 2048, 8192):
            L = ceil(2*np.log2(n))
            index = np.arange(L)
            log_g = -log(3) - (index+1)*log(2)
            log_ratio = np.full(L, log(2))
            log_ratio[-1] = 0
            log_d = -index/(8*K)
            log_d -= logsumexp(log_d)
            rho = n/(K + (index[:, None]+index[None, :]-6)/n)
            assert np.min(rho) >= 2
            geom = ln_geom(n, rho)
            ln_Z = np.logaddexp(geom, (n-1)*np.log(rho))
            ln_T = logsumexp(log(48)+log_ratio[:, None]+ln_Z-log_d[None, :])
            ln_B = logsumexp(log(72)+log_g[:, None]+geom)
            base = (n-1)*log(n/K)
            p_lo = (target*exp(6/n)*poisson.sf(n-1, 6*n)
                    * (1 - 2/n - 2/n**2 - 2.0**(-(n-1))))
            assert p_lo > target and base-1.5*K <= ln_B <= ln_T
            print(f"     {target:5.2f} {n:7d} {ln_B-base:16.6f} {ln_T-base:15.6f}")


if __name__ == "__main__":
    check_finite_path()
    check_transfer()
    check_exponents()
    check_endpoint()
    check_autonomous()
    check_group_reuse()
    print("All finite numerical checks passed.")

