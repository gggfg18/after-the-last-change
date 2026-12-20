"""Local KG response checks with exact integer jets and rational arithmetic.

K(f,g) = [phi_s(f),phi_{s+u}(g)]/i = integral g E12 f.  Spatial
monomials stand for germs with a smooth cutoff equal to one near zero.
Real derivative symbols (not Fourier symbols) are used throughout.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, factorial, isqrt

I = range(3)
zero = (0, 0, 0, 0)


class Poly(dict):
    """Polynomials at the origin in t,x,y,z modulo degree >4.

    In a path from momentum to field, steps with two spatial derivatives
    are outnumbered by zero-derivative steps by one. Through jet five at
    most four derivatives, spatial and coefficient-time combined, occur.
    """
    def __add__(p, q):
        r = Poly(p)
        for k, a in (q if isinstance(q, Poly) else {zero: q}).items():
            r[k] = r.get(k, 0) + a
        return Poly((k, a) for k, a in r.items() if a)

    __radd__ = __add__

    def __mul__(p, q):
        if not isinstance(q, Poly):
            return Poly((k, a*q) for k, a in p.items() if a*q)
        r = Poly()
        for k, a in p.items():
            for j, b in q.items():
                if sum(k) + sum(j) <= 4:
                    e = tuple(x+y for x, y in zip(k, j))
                    r[e] = r.get(e, 0) + a*b
        return r

    __rmul__ = __mul__

    def d(p, j):
        return Poly((e[:j]+(e[j]-1,)+e[j+1:], a*e[j])
                    for e, a in p.items() if e[j])

    def val(p):
        return p.get(zero, 0)


t, x, y, z = [Poly({tuple(int(i == j) for i in range(4)): 1}) for j in range(4)]
X = (x, y, z)
one = Poly({zero: 1})
unit = [tuple(int(i == j) for i in I) for j in I]
dirs = unit + [tuple(int(k in (i, j)) for k in I)
               for i, j in ((0, 1), (0, 2), (1, 2))]


def coefficients(s, jac):
    # A=N/sqrt(h), B=N sqrt(h) h^-1, C=N sqrt(h) V; positive near zero.
    a = 3 + x + 2*s + s*y + z*z
    b = [[24+s+y, -12+s*x, z], [-12+s*x, 12+x*s, s+y], [z, s+y, 3+z+s*s]]
    beta = [1+s+y, -1+z+s*s, 1+x+s*z]
    c = 84 + s + x*z
    return [a*jac, c*jac] + [v*jac for v in beta] + [v*jac for row in b for v in row]


def evolution(s, jac):
    rows = [coefficients(s, jac)]
    for _ in range(4):
        rows.append([v.d(0) for v in rows[-1]])

    def jets(f, n=5):
        field, momentum = [Poly()], [f]
        for j in range(n):
            q = p = Poly()
            for i in range(j+1):
                a, c, *v = rows[i]
                u, w = field[j-i], momentum[j-i]
                du = [u.d(l+1) for l in I]
                q += comb(j, i)*(a*w + sum(v[l]*du[l] for l in I))
                if j+1 < n:
                    flux = [v[l]*w + sum(v[3+3*l+k]*du[k] for k in I) for l in I]
                    p += comb(j, i)*(sum(flux[l].d(l+1) for l in I) + (-1)*c*u)
            field.append(q)
            momentum.append(p)
        return field
    return jets


def matrix(values):
    a, b, c, d, e, f = values
    x, y, z = (d-a-b)/2, (e-a-c)/2, (f-b-c)/2
    return [[a, x, y], [x, b, z], [y, z, c]]


def quad(M, k):
    return sum(M[i][j]*k[i]*k[j] for i in I for j in I)


def cof(M, i, j):
    a, b = [l for l in I if l != i]
    u, v = [l for l in I if l != j]
    return (-1)**(i+j)*(M[a][u]*M[b][v]-M[a][v]*M[b][u])


def sqrt(q):
    v = F(isqrt(q.numerator), isqrt(q.denominator))
    assert v*v == q
    return v


def recover(K):
    # First three jets for ordered f,g.
    _, A, T = K(one, 2)
    a = F(A.val())
    U = [K(l, 2)[2] + (-1)*l*T for l in X]
    beta = tuple(u.val()/(2*a) for u in U)
    # P = 2 beta.grad + p.  p = M/A^2, obtained from K''=P A.
    M = T*A + (-1)*sum(U[i]*A.d(i+1) for i in I)
    p = M.val()/a**2
    dp = [(M.d(i).val()*a - 2*M.val()*A.d(i).val())/a**3 for i in range(4)]
    inv = A + (-1)*a
    f = one*(1/a) + inv*(-1/a**2) + inv*inv*(1/a**3)
    # K''' = (P^2 + dP/ds + D) A, and D applied to 1 is -A C.
    C = -(K(f, 3)[3].val() - p*p - dp[0] - 2*sum(beta[i]*dp[i+1] for i in I))/a

    # Derivatives on powers of k.x isolate principal symbols. Even spatial
    # orders survive symmetrization, so these only require self-pairings.
    def odd(k):
        l = sum(X[i]*k[i] for i in I)
        return K(l*l, 3)[3].val()/(2*a), K(l*l*l*l)[5].val()/(24*a)

    data = {k: odd(k) for k in dirs}
    G = matrix([data[k][0]-3*sum(k[i]*beta[i] for i in I)**2 for k in dirs])
    det = sum(G[0][i]*cof(G, 0, i) for i in I)
    N = sqrt(sqrt(det/a**2))
    h = [[N*N*cof(G, i, j)/det for j in I] for i in I]
    V = C*a/(N*N)

    # Recover q=(beta.k)^2 again WITHOUT beta. 5 S2^2 - 4 S4 = (S2-8q)^2.
    roots = [sqrt(5*s*s-4*w) for s, w in data.values()]
    candidates = []
    for signs in product((-1, 1), repeat=6):
        Q = matrix([(data[k][0]+v*r)/8 for k, v, r in zip(dirs, signs, roots)])
        if min(Q[i][i] for i in I) < 0 or any(cof(Q, i, j) for i in I for j in I):
            continue
        if Q not in candidates:
            candidates.append(Q)
    assert candidates
    S = matrix([data[k][0] for k in dirs])
    for i in range(5):
        for j in range(5-i):
            k = i, j, 4-i-j  # 15 interpolation points on the simplex
            s, w = odd(k)
            assert s == quad(S, k)
            candidates = [Q for Q in candidates
                          if w == s*s + 4*s*quad(Q, k) - 16*quad(Q, k)**2]
    assert candidates == [[[beta[i]*beta[j] for j in I] for i in I]]
    return N, beta, h, V, N*N-quad(h, beta)


def flat(k, b, G):
    # Constant-coefficient massless propagator on a real derivative symbol.
    # A=1, N^2=sqrt(det G), h=N^2 G^-1. Only x has nonzero shift.
    u, v = 0, 1
    jets = []
    for _ in range(7):
        u, v = b*k[0]*u + v, G*u + b*k[0]*v
        jets.append(u)
    return jets


def main():
    K, L = evolution(t, one), evolution(2*t+3*t*t, 2+6*t)
    h = [[1, 1, 0], [1, 2, 0], [0, 0, 4]]
    for J, r in ((K, 1), (L, 2)):
        assert recover(J) == (6*r, (r, -r, r), h, 7, 31*r*r)
    f = one + x + y*z + x*x*y + z*z*y*y
    u, v = K(f), L(f)
    for m in range(1, 6):
        assert v[m].val() == sum(factorial(m)//factorial(j)*comb(j, m-j) *
                                 2**(2*j-m)*3**(m-j)*u[j].val()
                                 for j in range((m+1)//2, m+1))
    print("Exact variable-coefficient field jets, self-pair reconstruction, nonlinear relabelling OK")

    # Constant massless metrics with A=1, G=diag(1-3b²,1,1), beta=(b,0,0).
    # Every self-pair has zero even jets, S2=I, but S4 and proper time differ.
    def example(b):
        d = 1-3*b*b
        tau2 = sqrt(d)*(1-b*b/d)
        odd = []
        for k in product(range(3), repeat=3):
            s = sum(l*l for l in k)
            q = (b*k[0])**2
            u = flat(k, b, s-3*q)
            v = flat(tuple(-l for l in k), b, s-3*q)
            sym = [(p+r)/2 for p, r in zip(u, v)]
            assert sym[:5] == [1, 0, s, 0, s*s+4*s*q-16*q*q]
            assert u[1] == 2*b*k[0]  # ordered tests can see the sign
            odd.append(sym)
        return odd, tau2

    b = F(4, 13)
    assert example(b) == example(-b)
    assert all(x != y for x, y in zip(example(b), example(F(0))))
    f, g = [flat(unit[0], F(0), a**4) for a in (1, 2)]
    assert f[:2] == g[:2] and f[2] != g[2]  # A=1, N=a^3, h=a^2 I
    print("Ordered second-jet insufficiency, self-pair drift sign and fourth-jet ambiguity OK")


if __name__ == "__main__":
    main()
