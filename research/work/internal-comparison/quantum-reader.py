"""Small independent checks for C2–C9. Run python -B -W error quantum-reader.py.

All stopping probabilities and mean lengths at real biases use exact fractions.
Floating point is used for trigonometry, logarithms and a complex segment check.
"""
from cmath import exp
from fractions import Fraction as F
from math import comb, e, log, pi, sin, sqrt

ZERO, ONE = F(0), F(1)


def check_external():
    """C2–C4. Direct enumeration by Hamming weight and a complex phase sum."""
    for p0, p1 in ((.25, .75), (.42, .56)):
        a, delta = min(p0, 1 - p1), p1 - p0
        for n in (1, 7, 48, 135, 200):
            for p in (p0, p1):
                theta = pi / (2 * n * delta)
                err = sum(comb(n, j) * p**j * (1 - p)**(n - j)
                          * sin(theta * (j - n*p))**2 for j in range(n + 1))
                avg = ((1 - p)*exp(-2j*theta*p) + p*exp(2j*theta*(1 - p)))**n
                assert abs(err - (1 - avg.real)/2) < 5e-13
                assert err <= theta**2 * n * p * (1 - p) + 1e-14
                assert err >= min(.25, a*(1 - a)/(8*n*delta**2)) - 1e-14
                for nu in (.001, .02, .5):
                    assert (1 - (avg*exp(-n*nu)).real)/2 >= (1 - e**(-n*nu))/2 - 1e-14
        # C4. The averaged Bloch vector of a fixed planar gate decays.
        for p in (p0, p1):
            z = 1 - p + p*exp(.91j)
            assert abs(z)**300 < 1e-7
        # C5. Flip the first bit and replace the second by the newest mark.
        states = [[1., 0., 0., 0.] for _ in range(2)]
        for n in range(1, 9):
            for index, p in enumerate((p0, p1)):
                v = states[index]
                states[index] = [sum(v[2*(1-i):2*(1-i)+2])*q
                                 for i in range(2) for q in (1-p, p)]
                assert [j//2 for j, x in enumerate(states[index]) if x] == [n % 2]*2
            assert abs(sum(abs(x-y) for x, y in zip(*states))/2 - delta) < 1e-14
    print("C2-C5  binomial, phase, independent damping and fixed gate checks passed")


def operator_sum(raw, p, scale):
    """Construct the superoperator from the two physical input matrices."""
    d = len(raw[0])
    pairs = [(i, j) for i in range(d) for j in range(d)]
    return [[scale * ((1-p)*raw[0][i][k]*raw[0][j][l]
                      + p*raw[1][i][k]*raw[1][j][l])
             for k, l in pairs] for i, j in pairs]


def occupancy(t, discount=ONE):
    """Solve (I - discount T) v = |0><0| and return the diagonal and determinant."""
    n = len(t)
    d = int(sqrt(n))
    assert d*d == n
    rows = [[F(i == j) - discount*val for j, val in enumerate(row)] + [F(i == 0)]
            for i, row in enumerate(t)]
    det = ONE
    for j in range(n):
        q = max(range(j, n), key=lambda i: abs(rows[i][j]))
        if q != j:
            rows[j], rows[q] = rows[q], rows[j]
            det = -det
        pivot = rows[j][j]
        assert pivot
        det *= pivot
        for i in range(j+1, n):
            if not rows[i][j]:
                continue
            ratio = rows[i][j] / pivot
            for l in range(j+1, n+1):
                rows[i][l] -= ratio * rows[j][l]
    v = [ZERO] * n
    for i in reversed(range(n)):
        v[i] = (rows[i][-1] - sum(rows[i][j]*v[j]
                                  for j in range(i+1, n))) / rows[i][i]
    return v[::d+1], det


def check_bounds(p0, p1, err, m, dim):
    """C6. Both lower bounds apply to the actual worst-side error."""
    assert m >= 1 and 0 < err < F(1, 4)
    a, delta = min(p0, 1-p1), p1-p0
    ratio = float(2*err)**(-1/dim**2)/(2*e)
    assert m >= (float(a)/(2*float(delta)))**2*max(0, ratio-1)**2
    kl = float(p0)*log(p0/p1) + float(1-p0)*log((1-p0)/(1-p1))
    assert float(m)*kl >= float(1-2*err)*log((1-err)/err)


def check_qubit(p0, p1, eps):
    """C6, C7, C9. One no-click branch, two absorbing answers."""
    delta = p1-p0
    h = eps**2 * delta**2 / 324
    b = eps*h/36
    scale = (1-b)/(1+9*h*h/delta**2)
    raw = [[[ONE, -h*(x-p0)/delta], [h*(x-p0)/delta, 1-2*h]] for x in range(2)]

    def feedback(z, lam):
        v, det = occupancy(operator_sum(raw, z, scale), lam)
        age = sum(v)
        active = (1-lam)*age
        ans0 = lam*b*age
        return (ans0, 1-active-ans0), active, age, det

    errs, means = [], []
    for i, p in enumerate((p0, p1)):
        ans, active, age, _ = feedback(p, ONE)
        assert active == 0 and 0 < ans[1-i] <= eps and age <= 1/b
        errs.append(ans[1-i])
        means.append(age)
    m = max(means)
    check_bounds(p0, p1, max(errs), m, 2)
    # At real lambda the resolvent is also a direct stationary readout.
    lam = 1 - 1/(4*m)
    r = float(min(p0, 1-p1))/(2*sqrt(m))
    for i, p in enumerate((p0, p1)):
        ans, active, _, det = feedback(p, lam)
        assert ans[i] >= F(1, 2) and 0 <= active <= F(1, 4)
        for j in range(-4, 5):
            comp, _, _, q = feedback(complex(p, j*r/4), float(lam))
            assert abs(q) <= 16*float(det)
            assert abs(comp[1-i]) <= float(errs[i]) + 1e-7
        ans, active, _, _ = feedback(p, 1-eps/m)
        assert active <= eps and ans[1-i]+active <= 2*eps
    print("C6-C7,C9  d=2 eps=%.3g errors=(%.5g, %.5g) mean<=%.6g"
          % (eps, *errs, m))


def check_arms(p0, p1, k, factor):
    """C8. Compare one-episode renewal with direct feedback to the center."""
    d, delta = 2*k+1, p1-p0
    h = delta**2/factor
    scale = 1/(1+4*h*h/delta**2)
    b = scale*(2*h-h*h)
    tips = [k, 2*k]
    raw = []
    for x in range(2):
        a = [[(1-h)*F(i == j) for j in range(d)] for i in range(d)]
        for arm, weight in enumerate(((p1-x)/delta, (x-p0)/delta)):
            prev = 0
            for j in range(1, k+1):
                idx = arm*k+j
                a[idx][prev] += h*weight/2
                a[prev][idx] -= h*weight/2
                prev = idx
        raw.append(a)
    errs, means = [], []
    for truth, p in enumerate((p0, p1)):
        t = operator_sum(raw, p, scale)
        v, _ = occupancy(t)
        q = [b*v[j] for j in tips]
        assert 0 < q[1-truth] <= (2*h/delta**2)**k
        assert 0 < q[truth] and sum(q) <= 1 and sum(v) <= 2/h
        errs.append(q[1-truth]/sum(q))
        means.append(sum(v)/sum(q))
        # Fold every reset outcome into row zero of the continuing map.
        for column in range(d*d):
            i, j = divmod(column, d)
            residual = F(i == j) - sum(t[l*(d+1)][column] for l in range(d))
            t[0][column] += residual - b*F(i == j and i in tips)
        full, _ = occupancy(t)
        assert sum(full) == means[-1]
        assert b*full[tips[1-truth]] == errs[-1]
        assert b*sum(full[j] for j in tips) == 1
    check_bounds(p0, p1, max(errs), max(means), d)
    print("C8  d=%d h/delta^2=1/%d  worst error=%.6g  M*h=%.6g"
          % (d, factor, max(errs), max(means)*h))
    return max(errs), max(means)*h


if __name__ == "__main__":
    check_external()
    for accuracy in (F(1, 5), F(1, 20), F(1, 100)):
        check_qubit(F(1, 3), F(3, 5), accuracy)
    for length in (1, 2, 3):
        results = [check_arms(F(1, 3), F(3, 5), length, f) for f in (32, 128, 512)]
        err_ratio = results[-2][0]/results[-1][0]
        assert F(3, 4)*4**length <= err_ratio <= F(5, 4)*4**length
        assert F(3, 4) <= results[-2][1]/results[-1][1] <= F(5, 4)
