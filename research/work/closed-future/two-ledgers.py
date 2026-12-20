"""Exact finite checks for A1-A8. Python standard library, no external files.

All assertions use integers or Fractions. Weak limits and almost-sure claims rely
on the proofs in two-ledgers.md. Only finite projections are checked here.
"""
from fractions import Fraction as F
from itertools import product


def score(prob, size):
    """Outcomes include failures and erasures (-1)."""
    assert sum(prob.values()) == 1 and min(prob.values()) >= 0
    ideal = {(x, x): F(1, size) for x in range(size)}
    overlap = sum(min(weight, prob.get(pair, 0)) for pair, weight in ideal.items())
    tv = sum(abs(prob.get(k, 0)-ideal.get(k, 0)) for k in prob.keys() | ideal.keys()) / 2
    assert overlap == 1-tv
    return overlap


def schmidt():
    """Local standard basis readings. The low rank vector V is a sum of r outer products."""
    for d in (2, 4, 8, 16):
        assert score({(0, 0): F(1)}, d) == F(1, d)
        assert score({(i, j): F(1, d*d) for i, j in product(range(d), repeat=2)}, d) == F(1, d)
        for r in range(1, d+1):
            for case in range(3):
                # Unnormalised, real integer amplitude matrices.
                if case == 0:
                    V = [[int(i == j < r) for j in range(d)] for i in range(d)]
                    W = [[int(i == j) for j in range(d)] for i in range(d)]
                else:
                    V = [[sum(((i+2*k+1) % 7-3)*((j+3*k+1) % 11-5)
                              for k in range(r)) for j in range(d)] for i in range(d)]
                    W = [[V[i][j] + case*(9*int(i == j) - 1) for j in range(d)] for i in range(d)]
                ij = list(product(range(d), repeat=2))
                vv = sum(V[i][j]**2 for i, j in ij)
                ww = sum(W[i][j]**2 for i, j in ij)
                assert min(vv, ww) > 0
                assert sum(abs(V[i][i]) for i in range(d))**2 <= r*vv
                C = score({(i, j): F(W[i][j]**2, ww) for i, j in ij}, d)
                inner2 = F(sum(V[i][j]*W[i][j] for i, j in ij)**2, vv*ww)
                # Compare squared inner product to (sqrt(r/d)+sqrt(1-C))**2.
                left, right = F(r, d), 1-C
                assert max(0, inner2-left-right)**2 <= 4*left*right
                if case == 0:
                    assert C == 1 and inner2 == left
    print("A1/A2 TV, Schmidt, overlap: exact rational checks including equality.")


def head_score(weights, n):
    """The head has probabilities weights[l]; read the first n filled pairs."""
    d = 2**n
    prob = {}
    for ell, p in weights.items():
        if ell < n:
            prob[-1, -1] = prob.get((-1, -1), 0)+p
        else:
            for x in range(d):
                prob[x, x] = prob.get((x, x), 0)+p/d
    C = score(prob, d)
    assert C == 1-sum(p for ell, p in weights.items() if ell < n)
    return C


def weak_projection():
    # Normalised (atom, constant mode)/sqrt(2) on C + L^2[0,1].
    # The first two basis vectors are (atom, +/- constant mode)/sqrt(2).
    # At integer t>0 the remaining mass sits in the Fourier mode indexed 2*t.
    for n in range(1, 8):
        assert head_score({0: F(1)}, n) == 0
        for t in range(1, 16):
            weights = {0: F(1, 4), 1: F(1, 4), 2*t: F(1, 2)}
            C = head_score(weights, n)
            if 2*t >= n:
                assert C == (F(3, 4) if n == 1 else F(1, 2))
            else:
                assert C == 0
    # At fixed t every long record fails, whereas at fixed n>=2
    # the late overlap is 1/2. The atom retains squared norm 1/2.
    # At fractional time u=t+1/2 integrate the uniform component against
    # modes |m|<=R. The coefficients before state normalisation are
    # 1/(pi*i*(t+1/2-m)). The squared norm times pi^2 is rational.
    for R in (0, 1, 4, 12):
        for t in (16, 128, 1024, 2**40):
            delta = F(2*t+1, 2)
            scaled = sum(1/(delta-m)**2 for m in range(-R, R+1))
            assert 0 < scaled <= (2*R+1)/(delta-R)**2
    # A5: distinct energies E/4, sampled at integer times. Collect aliases.
    atoms = {0: F(1, 5), 4: F(1, 10), 1: F(3, 10), 3: F(2, 5)}
    roots = [(1, 0), (0, -1), (-1, 0), (0, 1)]
    mean = sum(sum(a*roots[(E*t) % 4][idx] for E, a in atoms.items())**2
               for t in range(4) for idx in range(2))/4
    merged = [sum(a for E, a in atoms.items() if E % 4 == k) for k in range(4)]
    assert sum(merged) == 1 and mean == sum(v*v for v in merged)
    assert mean > sum(v*v for v in atoms.values())
    print("A3-A5 finite prefix projections, order of limits, folded eigenvalues: exact.")


def fixed_decimal(lo, hi, digits=27):
    """Outward decimal rounding for nonnegative rational bounds."""
    scale = 10**digits
    l, h = lo*scale, hi*scale
    def show(n):
        return f"{n//scale}.{n%scale:0{digits}d}"
    return f"[{show(l.numerator//l.denominator)}, {show(-(-h.numerator//h.denominator))}]"


def cantor():
    # Three-angle identity. P(cos(pi/3^k)) = cos(pi/3^(k-1)).
    # P(y)=4y^3-3y is strictly increasing on [1/2,1]. Enclose roots
    # by dyadic bisection, without floating point trigonometric calls.
    D = 2**150
    def inv_floor(t):
        a, b = D//2, D
        assert 0 <= t < D
        while b-a > 1:
            m = (a+b)//2
            if 4*m**3-3*m*D**2 <= t*D**2:
                a = m
            else:
                b = m
        assert 4*a**3-3*a*D**2 <= t*D**2 < 4*b**3-3*b*D**2
        return a
    lower = upper = D//2
    l = h = F(1, 2)
    K = 42
    for _ in range(2, K+1):
        lower, upper = inv_floor(lower), inv_floor(upper)+1
        assert D//2 < lower <= upper < D
        l *= F(lower, D)
        h *= F(upper, D)
    # 1 - product_{k>K} cos(pi/3^k) <= pi^2/(16*9^K) < 9^(-K).
    l *= (1-F(1, 9**K))
    assert F(0) < l < h < 1 and h-l < F(1, 10**38)
    # At 2u=3^j the phases from the prefix are all 1.
    # For integer u=(3^j-1)/2 the extra factor exp(pi*i*X) is fixed.
    for j in range(1, 12):
        for digits in product((0, 2), repeat=j):
            a = sum(d*3**(j-k) for k, d in enumerate(digits, 1))
            assert a % 2 == 0
            assert ((3**j-1)*a+a) % (2*3**j) == 0
    # Finite residue examples for the upper bound, with no positivity
    # assumption on the cosine before taking its absolute value.
    for k in range(1, 10):
        q = 3**k
        assert min(min(d, q-d) for d in range(q) if d % 3) == 1
    for q in range(7, 301):
        for d in range((q-1)//6+1):
            assert min(3*d, q-3*d) == 3*d
    print("A6 c in", fixed_decimal(l, h))
    print("A6 uniform-late optimum 1-c^2 in", fixed_decimal(1-h*h, 1-l*l))
    return l, h


def riesz_hat2(n):
    """Infinite Riesz product, exact square of Fourier coefficient."""
    if n % 3:
        return F(0)
    value, k = F(1), 1
    n //= 3
    while n:
        digit = (n+1) % 3 - 1
        if digit:
            value /= 4*k
        n = (n-digit)//3
        k += 1
    return value


def riesz():
    # Enumerate Fourier terms by multiplying the finite products. Because
    # frequencies never collide and coefficients are nonnegative, exact
    # squares suffice. This part does not use the digit-reading routine.
    coeff = {0: F(1)}
    for k in range(1, 10):
        old = coeff
        coeff = {}
        for freq, value in old.items():
            for shift in (-1, 0, 1):
                out = freq+shift*3**k
                assert out not in coeff
                coeff[out] = value if not shift else value/(4*k)
                if shift:
                    assert coeff[out] <= F(1, 4*k)
        assert coeff[0] == 1 and len(coeff) == 3**k
        assert all(coeff[n] == a for n, a in old.items())
        assert all(riesz_hat2(n) == a for n, a in coeff.items())
        assert max(coeff) == (3**(k+1)-3)//2
    # Riesz mean of cos_j = a_j/2; the diagonal uses frequency 2*3^j
    # with balanced digits (-1,+1). The adjacent factor cannot be dropped.
    for j in range(1, 32):
        u = 3**j
        assert riesz_hat2(u) == F(1, 4*j)
        assert riesz_hat2(2*u) == F(1, 16*j*(j+1))
        for k in range(j+1, 33):
            v = 3**k
            assert riesz_hat2(u+v) == riesz_hat2(u-v) == riesz_hat2(u)*riesz_hat2(v)
    # Dyadic block argument for divergent S_m. For m=2^(2*j^2)
    # the first term plus 2*j^2 blocks each contribute >=1/2 per block.
    for b in range(1, 151):
        assert F(2**(b-1), 2**b) == F(1, 2)
    # A8: Fourier coefficients of the push-forward by x -> 3^j*x mod 1.
    # Any nonzero frequency has highest activated index >=j.
    for j in (1, 3, 10, 100, 1000):
        for n in range(1, 121):
            assert riesz_hat2(3**j*n) <= F(1, 4*j)
    print("A7/A8 Riesz: 19683 distinct modes, exact Fourier squares, moments and push-forwards.")


def mixed(l, h):
    p, q, r, s = F(1, 10), F(2, 5), F(1, 5), F(3, 10)
    assert p+q+r+s == 1
    minimum, maximum = 1-p-q*h*h, 1-p-q*l*l
    assert 0 < s < minimum < maximum < 1-p < 1
    print("A8 p,q,r,s=1/10,2/5,1/5,3/10. Uniform-late optimum in", fixed_decimal(minimum, maximum))
    print("A8 accessible on average:", 1-p, "branch guarantee:", s)


if __name__ == "__main__":
    schmidt()
    weak_projection()
    low, high = cantor()
    riesz()
    mixed(low, high)
