"""Independent spot checks for F. Run python -B -W error stored.py."""
from math import cos, sin, sqrt, exp, log, pi


def values(x, a):
    c, s, d = cos(x), sin(x), a*a-x*x
    q = -3*x*c*c+d*c*s
    dq = -3*c*c+4*x*c*s+d*(c*c-s*s)
    u = d*c*c/2
    # Radial/tangential Ricci eigenvalues from conformal transformation.
    rt = 2*c*c+4*x*c*s-d*(c*c+2*s*s)
    rr = rt-2*u
    R = rr+2*rt
    rho = R/2-1.5-u
    p = 1.5-R/6-u/3
    return q, dq, u, rr, rt, R, rho, p


def verify():
    err, det, speed, charge = 0., 10., 0., 0.
    a = 0.01
    for j in range(401):
        theta = pi*j/400
        x = a*cos(theta)
        q, dq, u, rr, rt, R, rho, p = values(x, a)
        charge += (sin(theta)**2)*q/(cos(x)**3)
        assert rho > p > 0 and rr > 1.99 and abs(q) < .031
        err = max(err, abs(R/2-1.5-u-rho), abs(rr-R/2+1.5-p+u),
                  abs(rt-R/2+1.5-p-u))
        h = 2e-6
        left, right = values(x-h,a), values(x+h,a)
        dr = 11*x*cos(x)**2-(a*a-x*x)*cos(x)*sin(x)
        err = max(err, abs((right[-1]-left[-1])/(2*h)-q),
                  abs((right[0]-left[0])/(2*h)-dq),
                  abs((right[-2]-left[-2])/(2*h)-dr))
        n = (1+q)/2
        V, dV = 1/n, -dq/(2*n*n)
        W = (rho+p+x)/2
        T = 1+2*x
        ds = (V*dr/2+W*dV)/T
        assert ds > 5 and W > .98
        det = min(det, (2*ds-n*dV)/4-n*n)
        speed = max(speed, V/(4*W))
    assert err < 1e-8 and abs(charge)<1e-12 and det > 1 and speed < .54
    print(f"F static: residual={err:.3g}, charge sum={charge:.3g}, "
          f"min tangent Hessian det={det:.6g}, max cs^2={speed:.6g}")
    diff = 0.
    for t in (-1.e3,-10.,-2.,-1.,-.25,-.04,-.01,0.,1.):
        y = exp(1/t) if t < 0 else 0.
        rate = -y*log(y)**2 if y else 0.
        if t < 0:
            diff = max(diff, abs(rate+y/(t*t)))
        assert -2*y*rate >= 0
        energy = force = exchange = 0.
        for sign in (-1,1):
            b = 1+sign*y/2
            k, dk = 1/b,-sign/(2*b*b)
            f = b/sqrt(2)
            assert 2/3 <= k <= 2
            diff = max(diff, abs(k*f-1/sqrt(2)), abs(dk*f+k*sign/(2*sqrt(2))))
            energy += k*f*f
            force += f/sqrt(2)
            exchange += dk*f*f
        diff = max(diff, abs(energy-1), abs(force-1), abs(exchange))
    assert diff < 1e-13
    print(f"F finite arrival: max normalized residual={diff:.3g}")
    print("F checks pass. Sampled identities only; see proof for all dates and uniqueness.")


if __name__ == "__main__":
    verify()
