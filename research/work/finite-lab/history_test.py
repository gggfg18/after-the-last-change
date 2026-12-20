"""P, Q, S. Run python -B -W error history_test.py. Python standard library only.

Independent Taylor coefficients track proper-time derivatives up to order 3.
All identities are checked only at orders supported by the original jets.
Point tests supplement the inequalities and theorems proved in the notes.
"""
from decimal import Decimal as D, localcontext
from itertools import combinations, product
from math import atan, exp, fsum, isclose, log, pi


def close(a, b, tol='1e-60'):
    a, b = D(a), D(b)
    if a != b:
        assert abs(a-b) <= D(tol) * max(abs(a), abs(b)), (a, b)


class Jet:
    """Coefficients of 1, t, t^2, t^3. t is a proper-time or directional step."""
    def __init__(self, *coefficients):
        self.c = list(map(D, coefficients)) + [D(0)] * (4 - len(coefficients))

    def __getitem__(self, i):
        return self.c[i]

    def dt(self):
        return Jet(self[1], 2*self[2], 3*self[3])

    def __neg__(self):
        return Jet(*(-x for x in self.c))

    def __add__(self, a):
        a = as_jet(a)
        return Jet(*(self[i]+a[i] for i in range(4)))

    __radd__ = __add__

    def __sub__(self, a):
        return self + (-a)

    def __rsub__(self, a):
        return a + (-self)

    def __mul__(self, a):
        a = as_jet(a)
        return Jet(*(sum(self[j]*a[i-j] for j in range(i+1)) for i in range(4)))

    __rmul__ = __mul__

    def __truediv__(self, a):
        a = as_jet(a)
        q = []
        for i in range(4):
            q.append((self[i]-sum(a[j]*q[i-j] for j in range(1, i+1)))/a[0])
        return Jet(*q)

    def __rtruediv__(self, a):
        return as_jet(a) / self

    def exp(self):
        q = [self[0].exp()]
        for i in range(1, 4):
            q.append(sum(j*self[j]*q[i-j] for j in range(1, i+1))/i)
        return Jet(*q)

    def ln(self):
        q = self.dt()/self
        return Jet(self[0].ln(), q[0], q[1]/2, q[2]/3)

    def __pow__(self, power):
        if power in (1, 2, 3, 4):
            return self if power == 1 else self * (self ** (power - 1))
        return (self.ln()*power).exp()


def as_jet(a):
    return a if isinstance(a, Jet) else Jet(a)


def evolve(value, velocity):
    # L'(s)=velocity(L). Compute the next coefficient by formal integration.
    L = Jet(value)
    for i in range(3):
        L.c[i+1] = velocity(L)[i]/(i+1)
    return L


def check_fluid(b, z=None, v=None):
    db = b.dt()
    ddb = db.dt()
    h = db/b
    n = 1/b**3
    rho = 3*(h**2 + 1/b**2) - D('1.5')
    Q = 2-2*(1+db**2+b*ddb)/b**2
    P = rho/3 + Q
    W = rho + P
    close((b**2).dt().dt()[0], ((2-Q)*b**2 - 2)[0])
    close(n[1], -3*h[0]*n[0])
    close(rho[1], -3*h[0]*W[0])
    # h' may be exponentially small next to either term on the RHS.
    close(h[1], 1/b[0]**2-W[0]/2)
    assert rho[0] > abs(P[0]) and W[0] > 1
    assert 3*W[0]/(4*n[0]) > 0
    # Differentiate sigma=ln(W*b^4/2)-z^2+J(v) before substituting P2.
    base = (W*b**4/2).ln()
    if z is not None:
        Qz = Q[1]/z[1]
        assert abs(Qz/z[0]) < D('1e-15')
        assert abs(rho[0]-D('1.5')) < D('1e-20')
        assert abs(P[0]-D('0.5')) < D('1e-20')
        dsigma = (base-z**2)[1]
        close(dsigma, -z[1]*(2*z[0]-Qz/W[0]))
    else:
        Qv = Q[1]/v[1]
        # For v>500 the omitted summand is <exp(-1000)<1e-434.
        tail = (-2*v[0]).exp() if v[0] <= 500 else D(0)
        Jv = (1+tail)/2+Qv**2
        dsigma = base[1] + v[1]*Jv
        close(dsigma, v[1]*(Jv+Qv/W[0]))
        assert Jv+Qv/W[0] >= D('0.25')
        assert b[0]**2 * W[0] > D('1.98')
        assert b[0]**2 * (rho[0]-P[0]) > D('0.98')
    assert dsigma > 0
    # Einstein equation, Lambda=3/2. In conformally flat dimension four,
    # K=2 Ric_ab Ric^ab-R^2/3 gives a second route to the curvature.
    r00 = (rho[0]+3*P[0])/2-D('1.5')
    rii = (rho[0]-P[0])/2+D('1.5')
    K = 12*((ddb[0]/b[0])**2 + ((1+db[0]**2)/b[0]**2)**2)
    close(K, 2*(r00**2 + 3*rii**2) - (3*rii-r00)**2/3)
    return K


def check_past():
    def rate(L):
        if L[0] < 11:
            return L**2*(1-(1-1/(11-L)).exp())
        return L**2

    vals = ['10.000000000001', '10.001', '10.1', '10.5', '10.9',
            '10.99', '11', '11.5', '12', '13', '14']
    for value in vals:
        L = evolve(value, rate)
        z = (-L).exp()
        F = (-(L**2)).exp()
        b = (-F).exp()
        assert 0 < b[0] < 1 and b[1] > 0
        close(z[1], -z[0]*rate(L)[0])
        close(b[1]/b[0], 2*L[0]*F[0]*rate(L)[0])
        if L[0] >= 11:
            # Direct synthesis at s=-1/L checks all three proper-time derivatives.
            s = Jet(-1/L[0], 1)
            z0 = (1/s).exp()
            b0 = (-(-1/s**2).exp()).exp()
            for j in range(4):
                close(b0[j], b[j])
                close(z0[j], z[j])
        check_fluid(b, z=z)
    x = D('1e-35')
    close(x/rate(Jet(10+x))[0], D('0.01'), '1e-33')
    assert D('1e9') * 10**8 * D(-80).exp() < D('1e-15')
    delta = 1-(-D(-100).exp()).exp()
    print(f"P: {len(vals)} past samples, 1-b(-infinity)={delta:.9E}, (L-10)/R -> 0.01")


def check_energy():
    # Q1,Q2 are flat at the origin. J and its first two derivatives there
    # are given by v/2+(1-exp(-2v))/4 alone.
    half3 = D('1.5')
    def E(V, sig, z, v):
        J = v/2+(1-(-2*v).exp())/4
        return half3*V**(-D(1)/3)*(sig+z**2-J).exp()

    # At fixed z and v the pressure shift Q and z^2-J(v) are constants.
    for value, shift in product(('0.7', '1', '1.3'), ('-0.3', '0', '0.1')):
        V, Q = D(value), D(shift)
        def material_volume(x, sigma):
            return half3*x**(-D(1)/3)*sigma.exp()-D('0.75')*x*Q
        row = material_volume(Jet(V, 1), Jet('0.02'))
        rho, pressure = row[0]/V, -row[1]
        temperature = material_volume(Jet(V), Jet('0.02', 1))[1]
        close(pressure, rho/3+Q)
        close(temperature/V, 3*(rho+pressure)/4)
        close((2*row[2])*V/(rho+pressure), D(1)/3)

    # Polarization: check the four axes and six sums of two different axes.
    for count in (1, 2):
        for indices in combinations(range(4), count):
            d, a, z, v = [D(int(i in indices)) for i in range(4)]
            jet = E(Jet(1,d), Jet(0,a), Jet(0,z), Jet(0,v))
            close(jet[1], -d/2+half3*(a-v))
            close(2*jet[2]/half3, 4*d*d/9-2*d*(a-v)/3+(a-v)**2+2*z*z+v*v)
            if a == v == 0:
                close(2*jet[2], 2*d*d/3+3*z*z)
    # Tangent remainder and volume-only quadratic upper bound of Q2--Q3.
    for radius, H in product(['0.93', '1', '1.15'], ['0', '0.03', '-0.2']):
        b, h = D(radius), D(H)
        V = b**3
        rho = 3*(h*h+1/b**2)-half3
        close(V*rho-half3+(V-1)/2, 3*V*h*h-(b-1)**2*(b+2))
    for V, z, sig in product(['0.95','1','1.05'], ['0','0.03'], ['0','0.02']):
        V, z, sig = D(V), Jet(z), Jet(sig)
        def excess(volume):
            return E(volume, sig, z, Jet(0))-half3+(volume-1)/2
        w = excess(Jet(V, 1))
        L = D(2)
        next_V = V - w[1]/L
        assert D('0.8') < next_V < D('1.2')
        assert 0 <= excess(Jet(next_V))[0] <= w[0]-w[1]**2/(2*L)+D('1e-150')
        assert 0 < 2*w[2] <= L
    for t in ('0.03', '0.5', '2'):
        s = Jet(t, 1)
        a = (2*s).exp()
        w = ((a-1)/(a+1))**2
        close(w[1], 2*w[0].sqrt()*(1-w[0]))
        w = (-1/s).exp()
        close(w[1], w[0]*w[0].ln()**2)
    print("Q, S4: tangent, pressure step, two hidden paths and 10 Hessian directions passed")


def integral(fn, a, b, count=2048):
    # Composite Simpson quadrature for independent finite-interval checks.
    step = (b-a)/count
    return step/3 * fsum((1 if j in (0,count) else 2 if j%2==0 else 4)
                         * fn(a+j*step) for j in range(count+1))


def check_futures():
    e = D(1).exp()
    bound = (24/e+108/e**2)/64**2
    assert bound < D('0.006')
    for p in map(D, ('1','1.5','2')):
        # Each octave costs 64 ln2 when p=1. For p>1 the octave
        # contributions are geometric with ratio 2^(1-p).
        blocks = [integral(lambda l: 64/l**float(p), 2.0**i, 2.0**(i+1))
                  for i in (0,1,2,3)]
        for a,b in zip(blocks,blocks[1:]):
            assert isclose(b/a, 2**(1-float(p)), rel_tol=1e-13)
        if p == 1:
            assert all(isclose(a,64*log(2),rel_tol=1e-13) for a in blocks)
            duration = 'infinite (no start from zero)'
        else:
            duration = str(int(64/(p-1)))
            total = blocks[0]/(1-2**(1-float(p)))
            assert isclose(total, float(duration), rel_tol=1e-13)
        # Positive-v material law, not a branch starting from zero when p=1.
        for value in ('1.000000000001', '1.001', '1.1', '1.5', '2', '3', '5', '8', '10'):
            L = evolve(value, lambda l: -(l**p)/64)
            v = 1/(L.exp()-e)
            G = (1-L**2).exp()
            b = 1-G
            l = L[0]
            assert 0 < b[0] < 1 and b[1] < 0 and v[1] > 0
            close(v[1], v[0]*(1+e*v[0])*(e+1/v[0]).ln()**p/64)
            close(b[1], -2*l**(p+1)*G[0]/64)
            close(2*b[2], 2*((p+1)*l**(2*p)-2*l**(2*p+2))*G[0]/64**2)
            assert abs(2*b[2]) <= bound
            check_fluid(b, v=v)
            if p > 1:
                since_start = 64*l**(1-p)/(p-1)
                x = Jet(since_start,1)
                explicit = ((p-1)*x/64)**(-1/(p-1))
                for j in range(4):
                    close(L[j], explicit[j])
        print(f"S: p={p}, time={duration}, first octave={blocks[0]:.9f}")
        if p == 1:
            continue
        t = D('1e-28')
        # Direct expansion at proper-time distance t to the singular endpoint.
        L = (1-(p-1)*Jet(t,-1)/64)**(-1/(p-1))
        b = 1-(1-L**2).exp()
        v = 1/(L.exp()-e)
        K = check_fluid(b, v=v)
        close(b[0]/t, D(1)/32, '1e-27')
        close((b[0]-t/32)/t**2, (p-1)/4096, '1e-26')
        close(v[0]*t, 64/e, '1e-27')
        close(K*t**4, 12*1025**2, '1e-27')
        # Independent conformal and null-affine integrals, scaled to unit intervals.
        def scaled_radius(r):
            l = (1-(p-1)*t*D(r)/64)**(-1/(p-1))
            return float((1-(1-l*l).exp())/t)
        conformal = integral(lambda r: 1/scaled_radius(r), 1.0,2.0,1024)
        affine = integral(scaled_radius, 0.0,1.0,32)
        assert isclose(conformal,32*log(2),rel_tol=1e-12)
        assert isclose(affine,1/64,rel_tol=1e-13)
        print(f"  b/t={b[0]/t:.8f}, K*t^4={K*t**4:.4f}, conformal octave={conformal:.9f}")
    accelerated = integral(lambda s: 2*exp(-s)/(1+exp(-2*s)),0.0,40.0,4096)
    assert isclose(accelerated,pi/2,rel_tol=1e-13)
    assert isclose(accelerated, 2*atan(1),rel_tol=1e-13)
    print("P/Q/S: all conservation, entropy, energy, curvature and endpoint checks passed.")


if __name__ == '__main__':
    with localcontext() as ctx:
        ctx.prec = 180
        check_past()
        check_energy()
        check_futures()
