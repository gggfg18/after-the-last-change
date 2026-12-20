"""D15, formula D5. Exact tests of local Jacobians, not a proof of a limit."""
from fractions import Fraction as Q
from itertools import product


def det(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1) ** i * x * det([row[:i] + row[i+1:] for row in rows[1:]])
               for i, x in enumerate(rows[0]) if x)


def check(d, r, rho, t, scale, u, v, shift):
    # t denotes the Minkowski time T. Both boosts have rational entries.
    assert t*t == r*r + rho*rho
    m, n = shift, -shift / 2

    def transform(col):
        z = [scale * x for x in col]
        for axis, p in ((1, u), (2, v)):
            c, h = (1+p*p)/(1-p*p), 2*p/(1-p*p)
            z[0], z[axis] = c*z[0]+h*z[axis], h*z[0]+c*z[axis]
        # S = Z0 + m Z1 + n Z2. The spatial chart coordinates are unchanged.
        z[0] += m*z[1] + n*z[2]
        return z

    basis = [[Q(i == j) for i in range(d+1)] for j in range(d+1)]
    s_t = transform(basis[0])[0]
    tangents = [[rho/t, Q(1)] + [Q(0)]*(d-1)]
    tangents.extend([[rho*x for x in col] for col in basis[2:]])
    rows = [list(row) for row in zip(*(transform(col) for col in tangents))]
    s_row, x_rows = rows[0], rows[1:]
    jac = det(x_rows)
    assert jac > 0 and s_t > 0
    # Replace one spatial row by dS to obtain the graph gradient via Cramer.
    grad = [det(x_rows[:i] + [s_row] + x_rows[i+1:])/jac for i in range(d)]
    mixed = m*grad[0] + n*grad[1]
    w = 1 - m*m - n*n + mixed
    rhs = scale**(d-1)*rho**(d-1)*(r*r/(t*t)*s_t + rho/t*s_row[0])
    assert w*jac == rhs
    return mixed != 0, s_row[0] < 0


if __name__ == "__main__":
    cases = product((2, 3, 4), ((3, 4, 5), (9, 40, 41), (99, 20, 101)),
                    (Q(1, 17), Q(1), Q(5)), (Q(-2, 3), Q(1, 4)),
                    (Q(-1, 3), Q(0), Q(2, 5)), (Q(0), Q(1, 20)))
    results = [check(d, *map(Q, triple), a, u, v, b)
               for d, triple, a, u, v, b in cases]
    mixed, negative = map(sum, zip(*results))
    assert mixed and negative
    print(f"D15 exact D5 checks: {len(results)}, nonzero mixed term: {mixed}, negative P: {negative}")
