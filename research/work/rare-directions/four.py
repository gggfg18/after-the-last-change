"""Finite checks of four.md, using only the Python standard library.
Run python -B -W error four.py. No simulation or disk writes.
"""
from math import exp, expm1, log, log1p, isclose


def constants(h, n, R):
    # Integer units of eta. Thus the residual on every empty site is exactly 1.
    X = 64*(n+1)*2**h
    total = X * 8 * 2**h * R**n
    K = (2**(h+3)-16) * R**n
    alpha_units = total // (2**h)
    assert K * X == total - 2*alpha_units
    assert X * R**n * 8 == alpha_units
    return X, total, K, alpha_units


def transfer(source, target, change, bias):
    """Unit-time linear mass transfer. Return P(end in target | start source).

    Forward and reverse ensemble fluxes a,b satisfy a-b=change, log(a/b)=bias.
    The scalar ODE damps differences between two starting laws by exp(-H),
    H = integral(a/p_source + b/p_target). Combine this damping with the
    known final marginal to compute the conditional probability.
    """
    assert source > change > 0 and target > 0
    H = (log1p(change/(source-change))/(-expm1(-bias))
         + log1p(change/target)/expm1(bias))
    cross = (change + target*(-expm1(-H)))/(source+target)
    other = (source*(-expm1(-H)) - change)/(source+target)
    assert 0 <= cross <= 1 and 0 <= other <= 1
    assert isclose(source*cross + target*(1-other), target+change,
                   rel_tol=1e-12, abs_tol=1e-8)
    return cross


def run_stage(h, n, R):
    """Propagate two tags: first-time waiters and the current successful batch."""
    X, total, K, A = constants(h, n, R)
    alpha = A/total
    # Sites 0,1,2,3 are physical U,B,C,D. Only jumps 2<->3 are scored.
    u, b = 0, 1
    P, Q = (2, 3) if h % 2 else (3, 2)
    mass = [total-A, A-2, 1, 1]
    assert sum(mass) == total
    gates = K*(1+2*n+6*(n-1)+1)
    bias = .01/gates
    gate_count = moved = variations = 0
    waiting = 1-alpha
    success = leakage = count = 0.
    # Exact probability of one forward jump and no other jump from P.
    once = (exp(-log(R)/R)-1/R)/(1-1/R)
    assert once >= 1-(1+log(R))/R

    def uncounted(i, j, units):
        nonlocal gate_count, moved
        assert i != j and {i, j} != {2, 3}
        prob = transfer(mass[i], mass[j], units, bias)
        mass[i] -= units
        mass[j] += units
        gate_count += 1
        moved += units
        return prob

    def carry(i, j, tag=0.):
        nonlocal leakage, variations
        assert mass[j] == 1 and 0 <= tag <= mass[i]/total + 1e-11
        old = mass[i]
        prob = uncounted(i, j, old-1)
        assert (mass[i], mass[j]) == (1, old)
        assert old*(1-prob) <= 1+1e-6
        leakage += tag*(1-prob)
        variations += 1
        return tag*prob

    for _ in range(K):
        assert mass[P] == mass[Q] == 1
        active = waiting * uncounted(u, P, X-1)
        waiting -= active
        for j in range(n):
            y = X * R**j
            assert mass[P] == y and mass[Q] == 1
            uncounted(b, Q, R*y-1)
            assert mass[Q] == R*mass[P]  # symmetrical flows
            assert (mass[P]+mass[Q])*8*R <= (1+R)*A
            count += (mass[P] + mass[Q]/R)*log(R)/total
            active *= once
            uncounted(P, b, y-1)
            if j == n-1:
                success += active
                uncounted(Q, b, R*y-1)
                break
            W, Z, work = mass[u], mass[b], mass[Q]
            carry(b, P)
            active = carry(Q, b, active)
            waiting = carry(u, Q, waiting)
            carry(P, u)
            active = carry(b, P, active)
            waiting = carry(Q, b, waiting)
            u, b = b, u
            assert (mass[u], mass[b], mass[P], mass[Q]) == (W, Z, work, 1)
        assert sum(mass) == total and min(mass) == 1
    assert mass[u] == A+K
    assert gate_count == gates and variations == 6*K*(n-1)
    entropy = moved*bias/total
    assert entropy <= .01
    assert leakage <= variations/total+1e-12
    assert waiting <= mass[u]/total+1e-11
    expected = 2*(1-2*alpha)*log(R)*(R**n-1)/(R-1)
    assert isclose(count, expected, rel_tol=1e-11)
    lower = 1-2*alpha-(K+variations)/total-n*(1+log(R))/R
    assert 0 < lower <= success+1e-11 <= 1
    direction = "C->D" if P == 2 else "D->C"
    print(f"h={h}, n={n}, R={R}, K={K}, {direction}, gates={gates}, "
          f"success={success:.9f} >= {lower:.9f}, E[count]={count:.6f}, "
          f"tag leakage={leakage:.3g}, preparation entropy={entropy:.6g}")


def large_parameters():
    # Check individual scale identities for n = 2**h, R=n**3, without
    # pretending to execute the recursively growing sequence of full stages.
    for h in range(3, 13):
        n = 2**h
        R = n**3
        X, total, K, A = constants(h, n, R)
        assert total-A-K*(X-1) == A+K
        assert K*(1+6*(n-1))*10 < A
        assert n*(1+log(R))/R <= 2**(-h)
    print("Integer scale checks for h=3,...,12 passed.")


if __name__ == "__main__":
    # Small illustrative n and R enable explicit enumeration of every gate.
    run_stage(3, 2, 12)
    run_stage(4, 2, 10)
    large_parameters()
    print("All finite checks passed.")

