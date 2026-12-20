"""E1-E3. Exact rational exterior algebra in the left-invariant S^3 frame.

Tests the unrestricted field equations, including variations away from
homogeneity.  Does not integrate the background solution.
"""
from fractions import Fraction as Q
from itertools import permutations, product


def orientation(p):
    if len(set(p)) < len(p):
        return 0
    return (-1)**sum(i > j for n, i in enumerate(p) for j in p[n+1:])


class Form(dict):
    def __add__(self, other):
        if other == 0:
            return self
        v = self.copy()
        for i, c in other.items():
            v[i] = v.get(i, 0)+c
        return Form((i, c) for i, c in v.items() if c)

    __radd__ = __add__

    def __neg__(self):
        return self*(-1)

    def __sub__(self, other):
        return self+(-other)

    def __mul__(self, other):
        if not isinstance(other, Form):
            return Form((i, c*other) for i, c in self.items() if c*other)
        v = {}
        for i, a in self.items():
            for j, b in other.items():
                ij = tuple(sorted(i+j))
                v[ij] = v.get(ij, 0)+orientation(i+j)*a*b
        return Form((i, c) for i, c in v.items() if c)

    __rmul__ = __mul__


I = range(4)
S = range(1, 4)
s = [Form({(i,): Q(1)}) for i in I]
dt = s[0]
eta = (-1, 1, 1, 1)
V0 = dt*s[1]*s[2]*s[3]
Lambda = Q(9, 4)
zero = Form()
# Unit round S^3.  d sigma^1 = -2 sigma^2 ^ sigma^3, cyclically.
ds = [zero]+[-sum(orientation((i,j,k))*s[j]*s[k]
                  for j,k in product(S, repeat=2)) for i in S]
perms = list(permutations(I))


def cofactors(e):
    # E_i is the signed product of all tetrad rows other than row i.
    out = []
    for i in I:
        a, b, c = (j for j in I if j != i)
        out.append((-1)**i*e[a]*e[b]*e[c])
    return out


def volume(e):
    return e[0]*e[1]*e[2]*e[3]


def action(e, pi, dphi, F, include_gravity):
    # pi^I and dphi held fixed under the tetrad variations.
    cof = cofactors(e)
    L = Q(1,2)*sum(eta[i]*pi[i]**2 for i in I)*volume(e)
    L += sum(pi[i]*dphi*cof[i] for i in I)
    if include_gravity:
        L += Q(1,4)*sum(orientation((i,j,k,l))*e[i]*e[j]*F[k,l]
                        for i,j,k,l in perms)-Lambda*volume(e)
    return L


def vary(data, i, delta, fun):
    # Centered difference is exact: each row enters at most linearly,
    # each auxiliary scalar component at most quadratically.
    plus, minus = list(data), list(data)
    plus[i] += delta
    minus[i] -= delta
    return Q(1,2)*(fun(plus)-fun(minus))


def check(sample, expect_solution=False):
    N, a, K, W, P, da, dK, dW, dP, dph = map(Q, sample)
    e = [N*dt]+[a*s[i] for i in S]
    pi = [P, Q(0), Q(0), Q(0)]
    dphi = dph*dt
    de = [zero]+[da*dt*s[i]+a*ds[i] for i in S]
    w = {(i,j): zero for i,j in product(I, repeat=2)}
    dw = dict(w)
    for i in S:
        w[0,i], w[i,0] = K*s[i], -K*s[i]
        dw[0,i] = dK*dt*s[i]+K*ds[i]
        dw[i,0] = -dw[0,i]
    for i,j,k in permutations(S):
        # The Levi-Civita coefficient is -1 in this convention.
        sign = orientation((i,j,k))
        w[i,j] = sign*(W-1)*s[k]
        dw[i,j] = sign*(dW*dt*s[k]+(W-1)*ds[k])

    T = [de[i]+sum(eta[j]*w[i,j]*e[j] for j in I) for i in I]
    F = {(i,j): dw[i,j]+sum(eta[k]*w[i,k]*w[k,j] for k in I)
         for i,j in product(I, repeat=2)}
    H = 1+K*K-W*W
    assert not T[0]
    for i,j,k in permutations(S):
        axial = 2*orientation((i,j,k))*s[j]*s[k]
        assert T[i] == (da-N*K)*dt*s[i]-a*W*axial
        assert F[0,i] == dK*dt*s[i]-K*W*axial
        assert F[i,j] == H*s[i]*s[j]+dW*orientation((i,j,k))*dt*s[k]

    U = cofactors(s)
    EC = {(i,j): sum(orientation((i,j,k,l))*e[k]*T[l]
                     for k,l in product(I, repeat=2)) for i,j in permutations(I,2)}
    for i,j,k in permutations(S):
        assert EC[0,i] == 2*a*(da-N*K)*U[i]
        assert EC[i,0] == -EC[0,i]
        assert EC[i,j] == 2*N*a*W*orientation((i,j,k))*U[k]

    # The auxiliary equations, and d(pi^I E_I) by Leibniz expansion.
    E = cofactors(e)
    aux = [vary(pi, i, Q(1), lambda p: action(e, p, dphi, F, False)) for i in I]
    assert aux == [(dph-N*P)*a**3*V0, zero, zero, zero]
    current = P*E[0]
    dcurrent = dP*dt*E[0]+P*(de[1]*e[2]*e[3]-e[1]*de[2]*e[3]+e[1]*e[2]*de[3])
    assert current == P*a**3*U[0]
    assert dcurrent == (dP*a**3+3*P*a*a*da)*V0

    # Source before using dphi=N*P dt, then on that constraint.
    tau = [-P*P*E[0]*Q(1,2)]+[a*a*(P*dph-N*P*P/2)*U[i] for i in S]
    if dph == N*P:
        assert tau == [eta[i]*P**2*Q(1,2)*E[i] for i in I]
    EE = [a*(3*H-(Lambda+P**2/2)*a*a)*U[0]]
    EE += [(2*a*dK+N*H-N*a*a*Lambda)*U[i]+tau[i] for i in S]
    for i, b in product(I, s):
        for grav, target in ((False, tau), (True, EE)):
            diff = vary(e, i, b, lambda rows: action(rows, pi, dphi, F, grav))
            assert diff == b*target[i]

    is_solution = not (any(EE) or any(EC.values()) or any(aux) or dcurrent)
    assert is_solution == expect_solution
    if is_solution:
        c = a**3*P
        assert dK == N*a*(Lambda-P**2)/3
        assert 2*K*dK-2*Lambda*a*da/3+2*c**2*da/(3*a**5) == 0


def checks():
    # Independent jets, including nonzero spatial torsion and off-shell dphi.
    for N, W, on in product((0, Q(5,3)), (0, Q(2,7), -3), (False, True)):
        P = Q(-3,2)
        check((N, Q(4,3), 2, W, P, -1, Q(3,4), -2, 7, N*P if on else 5))
    # Exact rational data solving 3*(1+K^2-W^2)=(Lambda+P^2/2)*a^2.
    # The first jet has W=1 on a purely rank-three history. The two
    # torsionless data sets have zero and nonzero lapse-normalized dK.
    check((0, 2, 3, 1, 3, 0, 0, 0, 0, 0), True)
    data = [(Q(4,3), Q(3,2), Q(1)), (Q(13,18), Q(3), Q(5,12))]
    for N, sign, (a, P, k0) in product((0, Q(7,4)), (-1, 1), data):
        K = sign*k0
        da = N*K
        check((N, a, K, 0, P, da, N*a*(Lambda-P**2)/3, 0, -3*P*da/a, N*P), True)
    print("E1-E3: exact S^3 exterior algebra; 12 off-shell and 9 on-shell jets")
    print("All torsion, curvature, connection, flux and 756 action variations passed")


if __name__ == "__main__":
    checks()
