"""Finite checks for D. These computations do not test arbitrary C^0 extensions."""
from decimal import Decimal as D, localcontext
from math import sqrt, hypot, tanh, asinh, isclose


def area_power(d, r):
    """Radial integral per unit solid angle on a fixed band at 1 <= rho <= 2."""
    # Elementary antiderivatives via integration by parts.
    vals = [asinh(2 / r) - asinh(1 / r), hypot(2, r) - hypot(1, r)]
    for k in range(2, d):
        upper = 2 ** (k - 1) * hypot(2, r)
        lower = hypot(1, r)
        vals.append((upper - lower - (k - 1) * r * r * vals[k - 2]) / k)
    return r * vals[d - 1]


def shell_checks():
    count = 0
    for d in (2, 3, 4, 7):
        for r in (0.5, 0.1, 0.001, 1.e-6):
            exact = area_power(d, r)
            N = 512
            numerical = 0.0
            for j in range(N + 1):
                rho = 1 + j / N
                w = 1 if j in {0, N} else 2 if j % 2 == 0 else 4
                numerical += w * r * rho ** (d - 1) / hypot(r, rho)
                # q=(q0,q0 omega) and Z=(T,rho omega) with Y=(6,0).
                q0 = 0.75
                assert hypot(r, rho) - q0 > rho - q0
                assert 6 - hypot(r, rho) > rho
            numerical /= (3 * N)
            assert isclose(exact, numerical, rel_tol=2.e-10)
            limit = (2 ** (d - 1) - 1) / (d - 1)
            assert limit / hypot(1, r) <= exact / r + 1.e-12
            assert exact / r <= limit + 1.e-12
            for a in (1.0, r, r * r, 0.5 / r):
                projected = (a / r) ** d * exact
                assert isclose(projected / a**d, exact / r**d, rel_tol=1.e-12)
                count += 1
    return count


def boosts():
    count = 0
    with localcontext() as context:
        context.prec = 150
        for value in ("0.1", "1", "2", "8", "16", "32", "64", "128"):
            lam = D(value)
            h = (lam / 2).exp()
            q = h * h
            ch, sh = (q + 1 / q) / 2, (q - 1 / q) / 2
            u = (h - 1 / h) / (h + 1 / h)
            for rho in (D("1.05"), D("1.5"), D("1.99")):
                r = rho / (h + 1 / h)
                t = (rho*rho + r*r).sqrt()
                z1 = -t * u
                zp = (rho * rho - z1 * z1).sqrt()
                assert zp > 0
                assert abs(zp * zp - 4*r*r*(1-u*u/4)) < D("1.e-135")
                newt = ch*t + sh*z1
                newz = sh*t + ch*z1
                assert abs(newt - t) < D("1.e-85")
                assert abs(newz + z1) < D("1.e-85")
                assert abs((newt*newt - newz*newz - zp*zp)/(r*r) - 1) < D("1.e-31")
                if value in ("32", "64", "128"):
                    assert r < D("0.000001")
                    assert zp / rho < D("0.000001")
                # Conjugate an orthogonal spatial reflection reversing the boost axis.
                # The two poles then have the same direction, as used in D10.
                forward = sh * ch + ch * sh
                time = ch * ch + sh * sh
                assert abs(float(forward / time) - tanh(2 * float(lam))) < 1.e-14
                count += 1
    return count


def graph_checks():
    count = 0
    # A flat null boundary patch in Minkowski space and a common future.
    for x1, x2 in ((1.0, 0.1), (1.1, 0.2), (1.2, -0.2)):
        rho = hypot(x1, x2)
        for du in (1.e-5, 1.e-4):
            p = (rho + du, x1, x2)
            y = (6., 0., 0.)
            z = (hypot(0.1, 1.6), 1.6 * x1 / rho, 1.6 * x2 / rho)
            mid = tuple((a+b)/2 for a,b in zip(p,y))
            for i in range(31):
                w = i / 30
                q = tuple((1-w)*a+w*b for a,b in zip(mid,z))
                for a,b in ((p,q),(q,y)):
                    assert b[0]-a[0] > hypot(b[1]-a[1],b[2]-a[2])
                    assert 0 < a[0]**2-a[1]**2-a[2]**2 < b[0]**2-b[1]**2-b[2]**2
                count += 1
    # In dimension one, u=t^2, phi=theta+ln(t), hence det g=-1/4.
    for t in (0.01, 0.25, 3, 100):
        for dt, dtheta in ((1.,0.),(0.,1.),(.5,1.)):
            du = 2*t*dt
            dp = dtheta + dt/t
            assert isclose(t*t*dp*dp-du*dp, -dt*dt+t*t*dtheta*dtheta,
                           abs_tol=1.e-11, rel_tol=1.e-12)
    return count


if __name__ == "__main__":
    print("D3: timelike interpolations", graph_checks(), "and 12 dimension-one pullbacks")
    print("D6-D7: shell volumes", shell_checks(), "checks; d=2,3,4,7")
    print("D9-D11: matched radius boost pairs", boosts(), "at rapidities up to 128")
