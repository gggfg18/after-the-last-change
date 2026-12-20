"""G8–G9 独立复核。只用标准库，运行 python -B -W error calendar-tests.py。"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from math import ceil, log


def matrix(n, entry):
    return [[entry(i, j) for j in range(n)] for i in range(n)]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mul(A, B):
    cols = list(zip(*B))
    return [[dot(row, col) for col in cols] for row in A]


def check_two_dates():
    err, success = F(1, 10), F(9, 10)
    target = float(success-err)*log(success/err)
    previous = 10
    for k in (2, 100, 10000, 10**8):
        b = err*(1-F(1, k))
        decay = (err-b)/(2*(success-b))
        assert 0 < decay < 1 and b+(success-b)*decay < err
        cost = float(success)*log(success/b) + float(err)*log(err/(1-b))
        assert target < cost < previous
        previous = cost
    assert previous-target < 1e-7
    print(f"G8  two-state cost {cost:.10f}, infimum {target:.10f}")

    # 晚日取 ln(1000)。对角元严格大于 1/d，逐个排除更小的状态数。
    for early, need in ((success, 10), (F(1), 11)):
        for d in range(1, need):
            assert early/d >= err
        d = need
        P = matrix(d, lambda i, j: F(1, d) + (int(i == j)-F(1, d))/1000)
        assert all(sum(row) == 1 for row in P)
        assert early*P[0][0] < err and early >= success
        print(f"G8  d={d}, fixed start, early correct {early}, late correct {1-early*P[0][0]}")

    # 确定读法，随机准备。F 精确保留小于 10^-60 的概率差。
    d, eta = 10, F(1, 20)
    v = [1, -11, 10] + [0]*(d-3)
    U = matrix(d, lambda i, j: F(1, d))
    V = matrix(d, lambda i, j: F(v[i]*v[j], dot(v, v)))
    W = matrix(d, lambda i, j: int(i == j)-U[i][j]-V[i][j])
    for A in (U, V, W):
        assert mul(A, A) == A
        for B in (U, V, W):
            if B is not A:
                assert all(x == 0 for row in mul(A, B) for x in row)
    Q = matrix(d, lambda i, j: -(1-eta)*V[i][j] - W[i][j])
    assert Q == [list(row) for row in zip(*Q)]
    assert all(sum(row) == 0 and all(x > 0 for j, x in enumerate(row) if i != j)
               for i, row in enumerate(Q))
    # t=20 ln 1001。由三个正交投影直接重建转移核。
    decay = F(1, 1001**20)
    P = matrix(d, lambda i, j: U[i][j] + decay*(1001*V[i][j]+W[i][j]))
    assert all(sum(row) == 1 and min(row) > 0 for row in P)
    late = success*P[0][0] + err*P[1][0]
    assert late < err < P[0][0] and (late-err)/decay == F(-56, 555)
    print(f"G8  d=10, random start, fixed reader, bracket {(late-err)/decay}, "
          f"late margin {float(err-late):.12g}")


def expm(Q, t):
    # 直接对 tQ 缩放、作泰勒展开再反复平方。未用重置事件的解析公式。
    n = len(Q)
    k = 0
    norm = max(sum(map(abs, row)) for row in Q)
    while t*norm > D(".25"):
        t /= 2
        k += 1
    M = matrix(n, lambda i, j: t*Q[i][j])
    S = term = matrix(n, lambda i, j: D(i == j))
    for r in range(1, 100):
        P = mul(term, M)
        term = matrix(n, lambda i, j: P[i][j]/r)
        S = matrix(n, lambda i, j: S[i][j]+term[i][j])
        if max(abs(x) for row in term for x in row) < D("1e-100"):
            break
    else:
        raise AssertionError("Taylor series did not converge")
    for _ in range(k):
        S = mul(S, S)
    return S


def kl(p, q):
    return sum(x*(x/y).ln() for x, y in zip(p, q) if x)


def calendar(m, err, micro=False):
    b = int(1/err) + 1
    k = ceil(4/(err-1/D(b)))
    xi = D(1)/k**2
    sizes = [b**i if micro else 1 for i in range(m)]
    group = [i for i, size in enumerate(sizes) for _ in range(size)]
    n = len(group)
    w = [D(1) if micro else D(b)**i for i in group]
    pi = [x/sum(w) for x in w]
    tol = D("1e-35")
    I = matrix(n, lambda i, j: D(i == j))
    resets, rates = [], []
    for level in range(2, m+1):
        r = sum(sizes[:level])
        Z = sum(w[:r])
        E = matrix(n, lambda i, j: (w[j]/Z if j < r else D(0)) if i < r else I[i][j])
        resets.append(E)
        rates.append(xi**level)
    Q = matrix(n, lambda i, j: sum(lam*(E[i][j]-I[i][j]) for E, lam in zip(resets, rates)))
    for i, row in enumerate(Q):
        assert abs(sum(row)) < tol and all(x > 0 for j, x in enumerate(row) if i != j)
        for j in range(n):
            assert abs(pi[i]*Q[i][j]-pi[j]*Q[j][i]) < tol
    dates = [D(0)] + [D(k)**(2*j+1) for j in range(2, m+1)]
    states = [expm(Q, t)[0] for t in dates]
    hits = []
    for level, (p, t) in enumerate(zip(states, dates)):
        assert abs(sum(p)-1) < tol and min(p) >= 0
        # 另按触发过的最高重置层次分组，独立检验整个分布。
        q = [x*(-t*sum(rates)).exp() for x in I[0]]
        for l, (E, lam) in enumerate(zip(resets, rates)):
            prob = (-t*sum(rates[l+1:])).exp()*(1-(-t*lam).exp())
            q = [x + prob*y for x, y in zip(q, E[0])]
        assert max(abs(x-y) for x, y in zip(p, q)) < tol
        hits.append(sum(x for x, g in zip(p, group) if g == level))
    assert min(hits) > 1-err
    floor = (1-2*err)*((1-err)/err).ln()
    spent = D(0)
    for j in range(m-1):
        mid = expm(Q, (dates[j]+dates[j+1])/2)[0]
        cost = kl(states[j], pi) - kl(mid, pi)
        assert floor <= kl(states[j], states[j+1]) <= cost+tol
        spent += cost
    initial = kl(states[0], pi)
    assert (m-1)*floor <= spent <= initial+tol
    assert abs(initial-D(sum(b**i for i in range(m))).ln()) < tol
    print(f"G9  m={m}, n={n}, e={err}, min correct {min(hits):.8f}, "
          f"lower {(m-1)*floor:.6f}, midpoint sum {spent:.6f}, initial {initial:.6f}")
    return hits


if __name__ == "__main__":
    check_two_dates()
    with localcontext() as ctx:
        ctx.prec = 115
        coarse = calendar(3, D(".4"))
        fine = calendar(3, D(".4"), micro=True)
        assert max(abs(x-y) for x, y in zip(coarse, fine)) < D("1e-35")
        calendar(5, D(".1"))
        calendar(6, D(".01"))
