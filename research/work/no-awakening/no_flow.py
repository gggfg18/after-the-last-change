"""Deterministic numerical spot checks of A3, A4, A11 and H. No file I/O."""
from math import pi
import numpy as np

nodes, weights = np.polynomial.legendre.leggauss(48)


def interval(length):
    return length * (1 + nodes) / 2, length * weights / 2


def equal(lhs, rhs):
    np.testing.assert_allclose(lhs, rhs, rtol=3e-12, atol=3e-13)


def fluid():
    """Direct contraction in a local orthonormal frame, including c_s=0,1."""
    rng = np.random.default_rng(250304)
    count = 0
    metric = np.diag([-1., 1., 1., 1.])
    for w in (0., .1, .5, .95, 1.):
        for i in range(240):
            V, sigma, z = rng.uniform([.8, -.2, -.2], [1.2, .2, .2])
            if i % 4 == 0:
                sigma = z = 0.  # A3 saturates when w=1
            if i == 0:
                V = 1.
            b, n = 1 + w + sigma, 1 / V
            E = np.exp(sigma + z*z) * V**(-w)
            rho = n * E
            P, W = w * rho, (1 + w) * rho
            H, delta = E + w * V, P - w
            D = H - b
            y = np.arctanh(V * delta / H)
            for shift in (y, -.27, .23):
                f = E * np.exp(-w * shift) + w * V * np.exp(shift)
                assert b - 2e-14 <= f <= H*np.cosh(shift) - V*delta*np.sinh(shift) + 2e-14
            assert (V*delta)**2 <= D*(2*b+D) + 2e-14
            if w == 1 and sigma == z == 0:
                equal((V*delta)**2, D*(2*b+D))

            L = rng.uniform(.4, 2.)
            r = (0., .97, .25, rng.uniform(0., .8))[i % 4]
            gamma = 1/np.sqrt(1-r*r)
            e = rng.standard_normal(3)
            e /= np.linalg.norm(e)
            U, X = gamma * np.r_[1., r * e], np.array([L, 0., 0., 0.])
            T = W * np.outer(U, U) + P * metric
            J = -T @ metric @ X + w*X - L*b*n*U
            B, d = n*b, n*D
            equal(J[0]/L, d + (gamma-1)*(W*(gamma+1)-B))
            for sign in (-1, 1):
                light = (J[0] + sign*(e @ J[1:]))/L
                equal(light, (B+d+sign*r*delta-B/gamma)/(1-sign*r))
                assert light > -3e-13
            tilt = rng.standard_normal(3)
            tilt *= .9999 / np.linalg.norm(tilt)
            for a in (tilt, .9999*e, -.9999*e):
                flux = np.r_[1., -a] @ J/L
                assert flux >= (1-np.linalg.norm(a))*J[0]/L - 3e-13
            count += 1
    print(f"A3/A4: {count} EOS and velocity samples, three spacelike tilts each")


def endpoint():
    """On the circle, Q_u + div J_b = S. Keep both endpoint terms."""
    x = 2*pi*np.arange(64)/64
    c, s = np.cos(x), np.sin(x)
    source = 1 + .25*s
    for t in (.25, .75, 1.4, 2.):
        u, du = interval(t)
        u = u[:, None]
        Q, Jb = -u*u*c + u*source, 2*u*s

        def integral(f):
            return 2*pi*(du @ f.mean(axis=1))

        def w(v):
            return v**2*c + .7*v*s + .1*v**3 + .5*v**2*np.sin(2*x)

        def wx(v):
            return -v**2*s + .7*v*c + v**2*np.cos(2*x)

        wu = 2*u*c + .7*s + .3*u**2 + u*np.sin(2*x)
        left = integral(Q*wu)
        transport = integral(Jb*(wx(t) - wx(u)))
        production = integral(source*(w(t) - w(u)))
        assert transport < 0 < production
        equal(left, transport + production)
    print("A11: signed weak identity at four endpoints")


def geometry(lam):
    """H2-H4 at a pole of C1, including the round limit lam=0."""
    a, b = np.sqrt(lam), np.sqrt(2*lam)

    def fields(x):
        z = np.cos(x)
        F, Y = np.cosh(a*z), np.cosh(b*z)
        return F, Y, Y/F

    def distance(x):
        # In h_o = Y^-2 gamma all meridians from the pole minimize up to pi.
        y = np.asarray(x)[..., None] * (1 + nodes)/2
        return x * ((1/fields(y)[1]) @ weights)/2

    diameter = distance(pi)

    def past(s):
        if s >= diameter:
            cap = pi
        else:
            low, high = 0., pi
            for _ in range(56):
                mid = (low + high)/2
                if distance(mid) < s:
                    low = mid
                else:
                    high = mid
            cap = (low + high)/2
        chi, dchi = interval(cap)
        F, _, N = fields(chi)
        dm = dchi * 4*pi*N*np.sin(chi)**2 / F**3
        return dm @ (s - distance(chi)), dm.sum()

    for s in (.15, .8, 1.9, diameter, 4., 9.):
        volume, rate = past(s)
        step = 1e-5
        slope = (past(s+step)[0] - past(s-step)[0]) / (2*step)
        assert rate > 0
        np.testing.assert_allclose(slope, rate, rtol=2e-8)
        if lam == 0:
            exact = pi*(s*s-np.sin(s)**2) if s < pi else 2*pi*pi*(s-pi/2)
            equal(volume, exact)

    pole = fields(0.)[2]
    # Dividing by the leading term changes the residual from O(s^6) to O(s^2).
    errors = [abs(past(s)[0] / (pi/3*(s*pole)**4) - 1) for s in (.08, .04, .02)]
    for coarse, fine in zip(errors, errors[1:]):
        assert 3.95 < coarse/fine < 4.05
    chi, dc = interval(pi)
    F, _, N = fields(chi)
    Z = dc @ (4*pi*N*np.sin(chi)**2/F**3)
    equal(pole/Z * (past(9.)[0] - past(4.)[0]), 5*pole)
    if lam:
        x = .7
        F, Y, N = fields(x)
        z = np.cos(x)
        grad = -np.sin(x)*(b*np.sinh(b*z) - N*a*np.sinh(a*z))
        # Compute da by complex steps and use the inverse (s,chi) metric.
        inv = np.diag([-1/N**2, F**2])
        h = 1.e-24j
        for scale in (.5, 2.):
            s = scale/abs(grad)
            da = np.imag([(s+h)*N, s*fields(x+h)[2]])/h.imag
            norm = da @ inv @ da
            equal(norm, -1+s*s*grad**2)
            if scale > 1:
                tangent = np.array([1., -.75*np.sign(grad)*Y])
                assert tangent @ np.linalg.inv(inv) @ tangent < 0 < norm
                assert da @ tangent < 0
            else:
                assert norm < 0
    print(f"H2-H4: lambda={lam}, optical diameter={diameter:.8f}, Z={Z:.8f}")


if __name__ == "__main__":
    fluid()
    endpoint()
    geometry(0.)
    geometry(.1)
