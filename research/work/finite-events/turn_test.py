"""Finite checks for G, with b=1/x, Phi=log(x), c=1/4.

Power m=1 gives G's r=1/x.  As an additional check, m=2 gives
r=int_x^infty b(t)/t^2 dt=1/(2*x^2).  The acceleration equations are
integrated only on a short window.  Large-x tests are local calculations,
not a simulation of many rotations or a proof of trapping.
"""
from math import pi, sin, cos, exp, expm1, log, log1p, sqrt, tanh
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

C = .25
DS = 1-1/sqrt(2.)


def polar(x, delta, m):
    """A=U/w, B, G/w and Cartesian Hessian/w in the local polar frame."""
    b = 1/x
    rho = 1+1/(m*x**m)
    lam = x**(m+1)                 # -dx/dr
    sn, cs = np.sin(delta), np.cos(delta)
    A = C*b*b+2*np.sin(delta/2)**2
    B = A+2*C*b**3+b*sn
    Bx = -2*C*b**3-b*sn-6*C*b**4-b**2*(sn+cs)  # fixed theta
    rr = lam**2*((1-(m+1)*b)*B-Bx)
    rt = lam*(sn+b*cs)/rho-sn/rho**2
    tt = cs/rho**2+lam*B/rho
    return A, B, np.array([lam*B, sn/rho]), np.array([[rr, rt], [rt, tt]])


def check_derivatives(m):
    """Complex-step differentiation, with the potential in Cartesian q."""
    err = 0.
    for x in (8., 17., 26.):
        w = exp(-x)
        rho = 1+1/(m*x**m)
        for d in (.125, .25, DS, .5, -1.3):
            theta = log(x)-d/x
            rot = np.array([[cos(theta), -sin(theta)],
                            [sin(theta), cos(theta)]])
            q = rho*rot[:, 0]
            turn = round(theta/pi)
            A, _, G, K = polar(x, -d/x, m)
            G, K = rot@G, rot@K@rot.T

            def direct(point):
                # U in units w(x), holding the denominator fixed.
                r = np.sqrt(point@point)
                X = (m*(r-1))**(-1./m)
                e = point/r
                D = np.arctan(point[1]/point[0])+turn*pi-np.log(X)
                e2 = np.array([-e[1], e[0]])
                V = C/X**2+1-e[0]*np.cos(np.log(X))-e[1]*np.sin(np.log(X))
                Y = polar(X, D, m)[2]
                W = np.exp(x-X)
                return W*V, W*(e*Y[0]+e2*Y[1]), -D*X

            step = 1.e-24j
            dU, dG, dd = [], [], []
            for e in np.eye(2):
                U, grad, phase = direct(q+step*e)
                dU.append(U.imag/step.imag)
                dG.append(grad.imag/step.imag)
                dd.append(phase.imag/step.imag)
            phase_grad = rot@np.array([-(1+d/x)*x**(m+1), -x/rho])
            for a, b in ((dU, G), (np.array(dG).T, K), (dd, phase_grad)):
                err = max(err, np.linalg.norm(a-b)/np.linalg.norm(b))
            # Verify R'=v'+y'G+y Hess(U)v without using the simplified
            # R' as input to the differentiation.
            H, y = .87, .41
            v = w*np.array([.27, -.61])
            va = -3*H*v-w*G
            dy = 1-3*H*y
            gd = direct(q+step*v)[1]
            deriv = va+w*((y+step*dy)*gd).imag/step.imag
            expected = -3*H*(v+y*w*G)+y*w*K@v
            err = max(err, np.linalg.norm(deriv-expected)/w)
            assert abs(direct(q)[0]-A) < 1.e-10
    assert err < 2.e-7, err
    return err


def boundaries(m):
    """Check directions for both d boundaries and three interior phases.

    Use R=w^(3/2)n and compute R'/w^(3/2) directly from G3.  Subtracting
    v and -yG in floating point here would erase the small remainder.
    """
    h, M = .1, 1.2
    margin = np.full(3, np.inf)
    for x in (75., 150., 300.):
        rho, lam = 1+1/(m*x**m), x**(m+1)
        root = exp(-x/2)
        for d in (.125, .21, DS, .43, .5):
            _, B, G, K = polar(x, -d/x, m)
            assert abs(B*x*x-(C+d*d/2-d)) < .6/x
            for H, y in ((h, 1/(3*M)), (h, 1/(3*h)), (M, 1/(3*h))):
                for alpha in np.arange(16)*pi/8:
                    n = np.array([cos(alpha), sin(alpha)])
                    V = -y*G+root*n                  # v/w
                    X = -lam*V[0]                   # x'/w
                    T = V[1]/rho                    # theta'/w
                    D = (1+d/x)*X-x*T               # d'/w
                    # Logarithmic derivative of |R|/w^(3/2).
                    Z = -3*H+y*root*(n@K@V)+1.5*root**2*X
                    margin[0] = min(margin[0], -Z)
                    margin[1] = min(margin[1], x*T/y)
                    if d in (.125, .5):
                        sign = 1 if d == .125 else -1
                        margin[2] = min(margin[2], sign*D*x*x/(y*lam**2))
    assert np.all(margin > .06), margin
    return margin


def short_orbit(m, perturb):
    """Lambda=3. Evolve the full coupled F1 equations in polar velocity
    components scaled by w0.  X=x-x0, T=theta-theta0 keep tiny drifts.
    The y equation is passive. No prescribed expansion rate is used.
    """
    A, mu, S = .95, .12, .25
    M, ell = 1/A, sqrt(3-2/A**2)
    h = ell*tanh(ell*S)
    y0 = 1/(3*M)
    x0 = 22. if m == 1 else 36.
    w0 = exp(-x0)
    d0 = .31+perturb*.03
    pot, _, G, _ = polar(x0, -d0/x0, m)
    V = -y0*G+perturb*sqrt(w0)*np.array([.08, -.11])
    E0 = w0*(pot+w0*(V@V)/2)
    p = sqrt(6/A**2-6-3*(mu/A)**2-2*E0)
    assert E0 < C*exp(-(x0-3))/(x0-3)**2

    def state(Y):
        u, H, z, zs, phi, X, T, vr, vt, y, loss = Y
        P = p*exp(-3*u)
        k = exp(-2*u)/A**2
        x = x0+X
        D = -d0/x0+T-log1p(X/x0)
        U, _, grad, _ = polar(x, D, m)
        return P, k, x, -x*D, exp(-X)*U, exp(-X)*grad

    def rhs(s, Y):
        u, H, z, zs, phi, X, T, vr, vt, y, loss = Y
        P, k, x, d, U, grad = state(Y)
        v2 = vr*vr+vt*vt
        dT = w0*vt/(1+1/(m*x**m))
        return [H, 1-H*H+(w0*U-P*P-zs*zs-w0**2*v2)/3,
                zs, -3*H*zs-3*z*k, P, -x**(m+1)*w0*vr, dT,
                -3*H*vr-grad[0]+dT*vt, -3*H*vt-grad[1]-dT*vr,
                1-3*H*y, 3*H*v2]

    init = [0., 0., mu, 0., 0., 0., 0., *V, y0, 0.]
    grid = np.linspace(0., 12., 241)
    out = solve_ivp(rhs, (0., 12.), init, t_eval=grid, method="DOP853",
                    rtol=2.e-13, atol=2.e-15, max_step=.055)
    assert out.success
    defects, residuals = [], []
    for s, Y in zip(grid, out.y.T):
        u, H, z, zs, phi, X, T, vr, vt, y, loss = Y
        P, k, x, d, U, grad = state(Y)
        E = w0*(U+w0*((vr*vr+vt*vt)/2+loss))
        total = E-w0**2*loss+(P*P+zs*zs+3*k*z*z)/2
        defects.append(abs(3*(H*H+k)-3-total))
        assert abs(E/E0-1) < 2.e-11
        assert H >= ell*tanh(ell*s)-1.e-12 and H <= M
        assert x > x0-3 and .125 < d < .5 and vt > 0.
        assert y0-1.e-12 <= y <= 1/(3*h)
        Z = np.linalg.norm([vr, vt]+y*grad)/(sqrt(w0)*exp(-1.5*X))
        residuals.append(Z)
    assert max(defects) < 2.e-11 and max(residuals) < 1.
    return max(defects), max(residuals)


def local_limits(m):
    """Check late coefficients at the local d'=0 root, R=0, y=1/(3L).
    This root is a diagnostic, not an asserted exact orbit.  Work in
    units of w and log s so no e^x is evaluated for very large x.
    """
    L = 1.7
    y = 1/(3*L)
    slope = DS*exp(-DS)*y
    errors = []
    for x in (100., 1.e3, 1.e5, 1.e7):
        rho = 1+1/(m*x**m)
        lam = x**(m+1)

        def sample(d):
            A, _, G, _ = polar(x, -d/x, m)
            X = y*lam*G[0]
            T = -y*G[1]/rho
            return ((1+d/x)*X-x*T)*x*x/(lam*lam*y), T, A, G

        d = brentq(lambda q: sample(q)[0], .125, .5, xtol=1.e-15)
        _, T, U, G = sample(d)
        E = U+exp(-x)*y*y*(G@G)/2    # E_q/w
        gap = -x*expm1(-d/x)          # x-z
        dslope = exp(-gap)*(x-gap)*T
        shift = -gap-log(slope)       # log s - x from e^z ~ slope*s
        logs = x+shift
        errors.append(max(abs(d-DS), abs(gap-DS), abs(dslope/slope-1),
                          abs(shift+log(DS*y)), abs(T*exp(shift)*logs-1),
                          abs(E*exp(shift)*logs**2/(3*L)-1)))
    assert errors[-1] < 2.e-6 and np.all(np.diff(errors) < 0), errors
    return errors[-1]


def main():
    for m in (1, 2):
        deriv = check_derivatives(m)
        margin = boundaries(m)
        err = local_limits(m)
        tests = np.array([short_orbit(m, p) for p in (-1, 0, 1)])
        print("G: m=%d, derivative error %.3g, min inward margins %s,"
              " local limit error %.3g" %
              (m, deriv, np.array2string(margin, precision=4), err))
        print("G: m=%d, 3 short orbits 0..12, max constraint error %.3g,"
              " max |R|/w^(3/2) %.3g" % (m, *tests.max(axis=0)))


if __name__ == "__main__":
    main()
