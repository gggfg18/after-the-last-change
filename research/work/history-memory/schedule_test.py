"""I. Cross-check convolution, field derivatives and regular short evolutions.

The dates are represented by their logarithms. The infinite test schedule is
Delta_n = (n+1)^2 * (1+3*(n%2)). The computed convolution sets g=0 after
the Nth knot and continues G as a constant. Explicit omitted-tail bounds
are included for the tested dates. The short ODE check uses this truncated
potential; it does not simulate the asymptotic theorem.
"""
from math import exp, log, pi, sqrt

import numpy as np
from scipy.integrate import solve_ivp


A = 16.
N = 56
indices = np.arange(N)
gaps = (indices+1.)**2*(1.+3.*(indices % 2))
knots = 2+np.r_[0., np.cumsum(gaps)]
slopes = np.r_[1., 1/gaps, 0.]
jumps = np.diff(slopes)
nodes, weights = np.polynomial.legendre.leggauss(20)


def coefficients(x):
    """Analytic primitives for the smoothed ramp and step at each jump.

    The direct formula for Phi can lose digits for very large x. Its
    independent check below uses the bounded local corrections instead.
    """
    t = x-knots
    den = A*A+t*t
    kernel = (2*A**3/pi)/den**2
    step = .5+(np.arctan(t/A)+A*t/den)/pi
    b = 1+jumps@step
    bx = jumps@kernel
    bxx = jumps@(-4*t*kernel/den)
    return b, bx, bxx


def phase(x):
    t = np.abs(x-knots)
    # (k*positive_part)(t) - positive_part(t) is even.
    offset = (A-t*np.arctan2(A,t))/pi
    G = (x-knots[0] if x<knots[0]
         else np.interp(x, knots, np.arange(N+1)))
    return G+jumps@offset


def quadrature(x):
    """Direct convolution in angular coordinates u=A tan(v).

    Integrate each original affine segment separately using Gauss nodes,
    including both half-lines. No primitive or jump coefficients used.
    """
    cuts = np.r_[pi/2, np.arctan((x-knots)/A), -pi/2]
    mids = .5*(cuts[1:]+cuts[:-1])
    widths = .5*(cuts[:-1]-cuts[1:])
    v = mids[:, None] + widths[:, None]*nodes
    u = A*np.tan(v)
    y = x-u
    G = np.where(y<knots[0], y-knots[0],
                 np.interp(y, knots, np.arange(N+1)))
    measure = (2/pi)*np.cos(v)**2 * weights * widths[:, None]
    gmeas = slopes[:, None]*measure
    den = A*A+u*u
    return np.array([np.sum(measure*G), np.sum(gmeas),
                     np.sum(gmeas*(-4*u/den)),
                     np.sum(gmeas*4*(5*u*u-A*A)/den**2)])


def potential(x):
    """L=1. Output V, V_X, V_XX, and b."""
    b, bx, bxx = coefficients(x)
    t = 3*np.exp(-x)
    return (t*b*b, -t*(b-2*bx), t*(1-3*bx/b+2*bxx/b), b)


def check_coefficients():
    grid = np.r_[[-12., 0., 5., 14., 77.], knots[:44],
                 .5*(knots[:44]+knots[1:45])]
    worst = np.zeros(4)
    for x in grid:
        b, bx, bxx = coefficients(x)
        assert b>0 and abs(bx/b)<=2/A
        assert abs(bxx/b) <= 25/(6*A*A)
        direct = quadrature(x)
        worst = np.maximum(worst, abs(np.array([phase(x), b, bx, bxx])-direct))
    assert np.max(worst) < 1.e-9, worst
    # Complex-step differentiation evaluates the chain rule d/dX = b^-1 d/dx.
    derivative_error = 0.
    for x in np.linspace(-7., 80., 52):
        V, VX, VXX, b = potential(x)
        assert V>0 and VX<0 and VXX>0
        h = 1.e-22
        Vh, VXh, _, _ = potential(x+1j*h)
        err = max(abs(Vh.imag/(h*b*VX)-1), abs(VXh.imag/(h*b*VXX)-1))
        derivative_error = max(derivative_error, err)
    assert derivative_error < 2.e-11
    # Jensen bound on the positive half-line, checked on a finite subinterval.
    integral = 0.
    for l, h in zip(knots[:42], knots[1:43]):
        for x, w in zip((h+l)/2+(h-l)/2*nodes, weights):
            integral += (h-l)/2*w*coefficients(x)[0]**2
    limit = A/pi+np.sum(1/gaps)
    assert 0<integral<limit
    print('I: quadrature discrepancies Phi/b/bx/bxx',
          ' '.join('%.2g'%z for z in worst))
    print('I: complex-step relative error %.3g; sampled b^2 integral %.6g'
          ' (truncated Jensen bound %.6g)'%(derivative_error,integral,limit))


def check_dates():
    # g beyond the cut is bounded by (N+1)^-2. For x<knots[N], the omitted
    # ramp contribution is at most that bound times k*(-u)_+ evaluated at
    # d=knots[N]-x, at most A^3/(3*pi*d^2)/(N+1)^2 by integrating u^-4.
    out = []
    for n in (4, 12, 24, 40):
        x = knots[n]
        vals = []
        for shift in (-4., 0., 4.):
            d = knots[N]-x-shift
            tail = A**3/(3*pi*d*d)/(N+1)**2
            vals.append(abs(phase(x+shift)-n)+tail)
        out.append(max(vals))
        assert vals[-1] < 1. and tail < 1.e-9
    assert all(y<x for x,y in zip(out,out[1:]))
    print("I: sampled maximal phase errors n=4/12/24/40, shifts -4,0,4",
          ' '.join('%.5g'%z for z in out))


def check_trajectory(v0):
    """Integrate FE40 with a homogeneous X: verify inverse and tracking."""
    a0, mu, x0 = .93, .1, 8.
    y0 = a0/3
    V, VX, _, _ = potential(x0)
    tracked = v0 is None
    if tracked:
        v0 = -y0*VX
    P0 = sqrt(6/a0**2-6-3*(mu/a0)**2-v0*v0-2*V)
    init = [log(a0), 0., mu, 0., x0, v0, y0, v0+y0*VX, phase(x0), 0.]

    def rhs(s, Z):
        z,H,f,g,x,v,y,R,X,I = Z
        V,VX,VXX,b = potential(x)
        K = exp(-2*z)
        P = P0*a0**3*exp(-3*z)
        E = .5*(P*P+v*v+g*g+3*K*f*f)+V
        return [H, (3+V-P*P-v*v-g*g)/3-H*H, g, -3*H*g-3*K*f,
                v/b, -3*H*v-VX, 1-3*H*y, -3*H*R+y*VXX*v, v, E]

    sol = solve_ivp(rhs, (0.,32.), init, method='DOP853', rtol=1.e-11,
                    atol=1.e-13, max_step=.18)
    assert sol.success
    errors = np.zeros(3)
    for s, Z in zip(sol.t, sol.y.T):
        z,H,f,g,x,v,y,R,X,I = Z
        V,VX,VXX,b = potential(x)
        K = exp(-2*z)
        P = P0*a0**3*exp(-3*z)
        E = .5*(P*P+v*v+g*g+3*K*f*f)+V
        err = [abs(3*(H*H+K)-3-E), abs(R-v-y*VX), abs(phase(x)-X)]
        errors = np.maximum(errors, err)
        # For the other starts, this checks only entry into the late band.
        if tracked or s>=16:
            assert abs(R) < exp(-1.5*x)
        if s>=16:
            assert .2 < v/(-VX) < .7 and .4 < v*exp(x)/b < 2.
    assert max(errors)<2.e-10
    assert sol.y[1,-1]>.9 and I>0 and v>0
    print("I: v0=%.4g; max constraint/tracking/phase errors %.2g %.2g %.2g;"
          " v/force at s=32 %.7f"%(v0,*errors,v/(-VX)))


def cubic_dates():
    """I7. Check the explicit cubic schedule separately from the convolution."""
    def score(X):
        m=3*X*X+4
        return m + 12*X/m
    grid=np.linspace(-20.,20.,4001)
    m=3*grid**2+4
    curvature=m**2+18*grid+216*grid**2/m**2-12/m
    diff=curvature-(score(grid)**2-score(grid+1.e-18j).imag/1.e-18)
    assert np.min(curvature)>0 and np.min(score(grid))>0
    assert np.max(abs(diff)/curvature)<2.e-14
    for n in [3,10,100,1000]:
        X=float(n)
        for j in range(8): X-=(X**3+4*X-n**3)/(3*X**2+4)
        assert 0<n-X<2/n
        print("I7: x=n^3 n=%d inverse %.10g  n*(n-X)=%.7g"%(n,X,n*(n-X)))
    # In the x variable the tail of the kinetic budget uses b^2 dx=dX/m.
    from scipy.integrate import quad
    integ,_=quad(lambda u: 1/(3*u*u+4),0.,np.inf)
    assert abs(integ-pi/(4*sqrt(3)))<1.e-12


if __name__ == '__main__':
    cubic_dates()
    check_coefficients()
    check_dates()
    for initial in (None, -.5, 0., .5):
        check_trajectory(initial)
