"""Fast birth-death chain. Exact dyadic lower matrices and missing mass.

M is reflecting, pi_i=2^(-i-1) is left unnormalized and c_i=2^i.
An absorbing top instead gives zero probability below it when started
there. Avoid diagonalizing a matrix with rates from 2 to 4^M.
"""
from fractions import Fraction as F
from math import factorial


M = 32
BITS = 704
BASE = 1 << BITS


def unit_step():
    """Enclose exp(Q/4^M) from below on the integer grid 2^(-BITS).

    A=I+Q/4^M is stochastic. Use the first K+1 terms of the Poisson
    expansion with mean one. An odd alternating sum bounds exp(-1)
    from below. Every product thereafter has nonnegative entries.
    """
    nu = 4**M
    kmax = 141
    stay = [nu - (4**j if j > 0 else 0) - (2*4**j if j < M else 0)
            for j in range(M+1)]
    assert min(stay) >= 0 and kmax % 2 == 1
    fac = factorial(kmax)
    inv_e = BASE * sum((-1)**j * (fac // factorial(j))
                       for j in range(kmax+1)) // fac
    mat = []
    for i in range(M+1):
        row = [0]*(M+1)
        row[i] = BASE
        total = row.copy()
        for k in range(1, kmax+1):
            # Multiply on the right by A/k, keeping the lower grid point.
            row = [(row[j]*stay[j] +
                    (row[j-1] << (2*j-1) if j else 0) +
                    (row[j+1] << (2*j+2) if j < M else 0)) // (nu*k)
                   for j in range(M+1)]
            for j in range(M+1):
                total[j] += row[j]
        mat.append([(x*inv_e) >> BITS for x in total])
    return mat


def square(mat):
    cols = list(zip(*mat))
    return [[sum(a*b for a, b in zip(row, col)) >> BITS
             for col in cols] for row in mat]


def reflected():
    """Store the top row at each t=4^(-k).  No cancellation or rescaling."""
    mat = unit_step()
    store = {}
    for k in range(M, -1, -1):
        missing = [BASE - sum(row) for row in mat]
        assert min(missing) >= 0 and max(missing) < (BASE >> 600)
        # Reversibility implies pi_M P(M,j)=pi_j P(j,M).
        for j in range(M+1):
            assert mat[M][j] <= (mat[j][M]+missing[j]) << (M-j)
            assert mat[j][M] << (M-j) <= mat[M][j]+missing[M]
        store[k] = (mat[M], missing[M])
        if k:
            mat = square(square(mat))
    print("M=32, all 33 dyadic dates: missing probability < 2^-600.")
    return store


def event(store, k, n):
    """Interval for the infinite reflected probability at t=4^(-k).

    A_m(t)=P^m_t(m,[0,n]). Extend the smaller chain's backward solution
    constantly above M. Its difference from a larger reflecting chain
    is the integral of P_s(above M) A_M'(t-s). The derivative is
    nonnegative by order and at most 4^(n+1) P^M_t(M,[0,n+1]).
    For D_i=integral_0^t P_s(i) ds/pi_i in the larger chain, flux gives
    2^i (D_{i+1}-D_i)=P_t([0,i]) <= 1 below its starting top.
    At j>M, D_j<=t/pi_k+sum_{i>=k}2^-i=4 sqrt(t).
    Thus the correction is at most 2^(2n+3-k-M) times that CDF.
    """
    assert 0 <= n < M and 0 <= k <= M
    row, err = store[k]
    a = sum(row[:n+1])
    b = a + row[n+1] + err
    cap = F(b, BASE) * F(2)**(2*n+3-k-M)
    return max(F(0), F(a, BASE)-cap), F(a+err, BASE)


def digits(lo, hi):
    """Outward-rounded common exponent, using only rational arithmetic."""
    assert 0 < lo <= hi
    scale = 1
    exponent = 0
    while hi*scale < 1:
        scale *= 10
        exponent -= 1
    # Five places after the decimal point in the displayed mantissas.
    a = (lo * scale * 100000) // 1
    b = -((-hi * scale * 100000) // 1)
    return ("[%d.%05d,%d.%05d]e%d"
            % (a//100000, a%100000, b//100000, b%100000, exponent))


def hitting_times():
    """Verify Q E_i[tau_n]=-1 for all pairs n<i<=M."""
    for n in range(M):
        u = [F(0)]*(M+1)
        for j in range(n, M):
            tail = F(1, 2**(j+1))-F(1, 2**(M+1))
            u[j+1] = u[j]+tail/(2**j)
        assert u[M] <= F(2, 3*4**n)
        for j in range(n+1, M+1):
            drift = 4**j*(u[j-1]-u[j])
            if j < M:
                drift += 2*4**j*(u[j+1]-u[j])
            assert drift == -1
    print("All 528 ordered downward mean hitting times verified exactly.")


def small_time(store):
    for k in (3, 6, 9, 12, 15, 18, 20):
        lo, hi = event(store, k, 0)
        n, t = k+1, F(1, 4**k)
        # Time simplex upper bound. Lower bound uses the last n jumps
        # in equal subwindows after arriving at n by the first half.
        raw = t**n * 4**(n*(n+1)//2)
        assert 0 < lo <= hi <= raw/factorial(n)
        exponent = 2*t + 3*t*sum(4**j for j in range(1, n+1))/(2*n)
        # The coarse bound e^(-x) >= 3^(-ceil(x)) suffices.
        assert lo >= F(2, 3)*raw/(2*n)**n * F(1, 3)**(-((-exponent)//1))
        # Relative width also accounts for the omitted states above M.
        assert (hi-lo) / hi < F(1, 30)
        print("t=4^(-%d)  P_infty(X_t=0) in %s" % (k, digits(lo, hi)))


def resolution(store):
    # F_n(s)=P_{s*4^-n}(infty,[0,n]); shifting the lower endpoint to
    # -n gives |F_n(s)-F(s)|<=s*4^-n by the first possible crossing.
    last = F(0)
    for j in (-3, -2, -1, 0, 1, 2, 3):
        lo, hi = F(0), F(1)
        for k in range(5, 18):
            left, right = event(store, k, k+j)
            err = F(1, 4**k)
            lo, hi = max(lo, left-err), min(hi, right+err)
        assert last < lo <= hi < 1
        last = hi
        print("critical F(4^%d) in %s" % (j, digits(lo, hi)))


def moments(store):
    # f(i)=4^(-i).  Its Neumann flux at infinity vanishes. Check the
    # continuous observables separately from fixed finite-resolution ones.
    f = [F(1, 4**j) for j in range(M+1)]
    for i in range(M):
        for p, expected in [(1, F(3, 2)-3*(i == 0)),
                            (2, F(105, 8)*f[i]-15*(i == 0))]:
            qf = 2*4**i*(f[i+1]**p-f[i]**p)
            if i:
                qf += 4**i*(f[i-1]**p-f[i]**p)
            assert qf == expected
    for k in (4, 8, 12):
        t = F(1, 4**k)
        cdfs = [event(store, k, j) for j in range(M)]
        for p, target in [(1, F(3, 2)), (2, F(315, 32))]:
            w = [f[j]**p-f[j+1]**p for j in range(M)]
            lo = sum(a*l for a, (l, _) in zip(w, cdfs))/t**p
            hi = (sum(a*r for a, (_, r) in zip(w, cdfs))+f[M]**p)/t**p
            # Dynkin's identity and the increasing probability at zero.
            error = (3 if p == 1 else 15/t + F(315, 16))*cdfs[0][1]
            assert target-error <= hi and lo <= target
            assert 0 < lo and (hi-lo)/target < F(1, 100)
            if k == 8:
                print("t=4^-8  E[(4^-X_t/t)^%d] in %s" % (p, digits(lo, hi)))


if __name__ == "__main__":
    hitting_times()
    rows = reflected()
    small_time(rows)
    resolution(rows)
    moments(rows)
