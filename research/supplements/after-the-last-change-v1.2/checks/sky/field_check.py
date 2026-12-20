"""Reproduce the dimensionless Maxwell field witness (Python 3, standard library).

Set R' = R/2 and center the spacetime test at conformal distance R/2.
With time and space measured in units of R', let
    B(r) = exp(-1/(1-r*r)) if 0 <= r < 1, 0 otherwise,
    I_j = integral_0^1 r^j B(r) dr, a = 1/5, b = 2/5,
    g(s) = B(|s|/a)/(2*a*I_0), f(y) = B(|y|/b)/(4*pi*b^3*I_2).
The actual test includes the factor (R')^(-4). Fourier phases use angular
frequency, exp(-i q x), with no 2*pi inside the exponent.

Numerical checks compare three quadrature resolutions, bound both omitted
tails, check the Planck integral, and recover an independent small-theta
expansion. The resolution comparison is empirical, not interval arithmetic.
Run: python field_check.py
"""
from functools import lru_cache
from math import cos, exp, expm1, fsum, pi, sin, sqrt

A, B = 1/5, 2/5
THETAS = tuple(0.4 / (2**i) for i in range(6))
UPPER = (1 + 1/sqrt(2)) * (1 + 8/(3*pi)) * 128*pi**3/45


def bump(r):
    return exp(-1/(1-r*r)) if 0 <= r < 1 else 0.0


def integrate(fun, endpoint, n):
    """Composite Boole rule on [0, endpoint], with n equal subintervals."""
    if n <= 0 or n % 4:
        raise ValueError('Expected a positive multiple of four')
    h = endpoint/n
    weights = (14, 32, 12, 32)
    interior = fsum(weights[i % 4] * fun(i*h) for i in range(1, n))
    return (2*h/45) * (7*(fun(0.0) + fun(endpoint)) + interior)


def transforms(n):
    # Trapezoid rule on [0,1]. The cosine and radial sinc integrands are
    # even at zero and flat at one, so all odd endpoint derivatives vanish.
    grid = [(i/n, bump(i/n) * (1.0 if i else 0.5) / n) for i in range(n)]
    i0, i2, i4 = (fsum(w*r**j for r, w in grid) for j in (0, 2, 4))

    @lru_cache(maxsize=None)
    def weight(q):
        if q == 0:
            return 1.0
        aq, bq = A*q, B*q
        g = fsum(w*cos(aq*r) for r, w in grid) / i0
        f = fsum(w*r*sin(bq*r) for r, w in grid) / (bq*i2)
        return (g*f)**2

    # |g_hat f_hat|^2 = 1 - curvature*q^2 + O(q^4).
    curvature = A*A*i2/i0 + B*B*i4/(3*i2)
    return weight, curvature


def d_tail(qmax):
    # Twice integrating by parts bounds |g_hat| by ||B''||_1/(I0*(a*q)^2)
    # and |f_hat| by ||(r*B)''||_1/(I2*(b*q)^3). B'' changes sign once:
    # its sign is that of 6*r^4-2. Hence ||B''||_1 = 2 max|B'| <= 16/e^2.
    # For I_j use the lower bound from r in [0,1/2] alone.
    g2 = 16*exp(-2)
    f2 = g2 + 2*exp(-1)
    i0_min, i2_min = bump(0.5)/2, bump(0.5)/24
    bound = g2*f2 / (i0_min*i2_min*A**2*B**3)
    return bound**2 / (6*qmax**6)


def thermal_tail(zmax):
    # Uniform bound on the dimensionless scaled integral, since the
    # transforms of normalized, nonnegative test functions have modulus <= 1.
    return (zmax**3+3*zmax**2+6*zmax+6)/expm1(zmax)


def calculate(n, qmax, nq, zmax, nz):
    weight, c2 = transforms(n)
    d = integrate(lambda q: q**3 * weight(q), qmax, nq)
    # z = q/theta_prime avoids sampling an increasingly narrow thermal peak.
    def planck(z):
        return z**3/expm1(z) if z else 0.0
    reference = integrate(planck, zmax, nz)
    limit = exp(-0.5)*pi**4/(480*d)
    rows = []
    for theta in THETAS:
        t = theta/2
        scaled = integrate(lambda z: planck(z)*weight(t*z), zmax, nz)
        v = 2*t**4*scaled/d
        difference = -exp(-0.5)*expm1(-v/2)/2
        ratio = difference/theta**4
        rows.append((theta, v, difference, ratio, UPPER*theta**4))
    return d, limit, rows, reference, c2


def main():
    print('n, q_max, n_q, z_max, n_z, J, limit, relative Planck error')
    results = []
    settings = ((128, 128, 256, 32, 256),
                (256, 256, 1024, 40, 640),
                (512, 512, 4096, 48, 1536))
    for setting in settings:
        result = calculate(*setting)
        results.append(result)
        d, limit, rows, ref, c2 = result
        print(*setting, '%.12g %.12g %.3g' % (d, limit, abs(ref/(pi**4/15)-1)))
    d, limit, rows, ref, c2 = results[-1]
    mid = results[-2]
    err = max([abs(mid[0]/d-1)] +
              [abs(old[k]/new[k]-1) for old, new in zip(mid[2], rows)
               for k in (1, 2, 3)])
    print('Max relative change, medium to fine: %.3g' % err)
    print('Absolute omitted tails, J and scaled thermal integral: %.3g %.3g' %
          (d_tail(settings[-1][1]), thermal_tail(settings[-1][3])))
    print('theta      v                 delta_p           delta_p/theta^4   upper*theta^4')
    for row in rows:
        print('%-10g %.10e  %.10e  %.10e  %.10e' % row)
        if not 0 < row[2] <= min(1.0, row[4]) or not row[3] <= limit:
            raise ArithmeticError('Witness outside its bounds')
    # Integral z^5/(exp(z)-1) dz = 8*pi^6/63. Therefore
    # (1 - (delta_p/theta^4)/limit)/theta^2 -> (10*pi^2/21)*curvature.
    theta, _, _, ratio, _ = rows[-1]
    observed = (1-ratio/limit)/theta**2
    predicted = 10*pi**2*c2/21
    print('Upper coefficient: %.12g' % UPPER)
    print('Quadratic correction, numerical and analytic: %.10g %.10g' %
          (observed, predicted))
    if (err > 1e-7 or abs(ref/(pi**4/15)-1) > 1e-8 or
            abs(observed/predicted-1) > 1e-3 or
            d_tail(settings[-1][1])/d > 1e-7 or
            not all(a[3] < b[3] for a, b in zip(rows, rows[1:]))):
        raise ArithmeticError('Convergence or small-parameter check failed')
    print('Checks passed. Use six significant digits for the numerical table.')


if __name__ == '__main__':
    main()
