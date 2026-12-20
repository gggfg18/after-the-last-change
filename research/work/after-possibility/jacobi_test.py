"""Fixed-law, fixed-energy Jacobi branches and flux estimates (no random sampling).

H=(p_x**2+p_y**2-F(x)**2)/2.  For x>0,
F(x)=integral_0^x u**(alpha-1)*(1-cos(log u)) du. F=0 otherwise.
The returned delay is 2*(inbound travel to a simple turning point - T0).
The quadrature below uses the root log coordinate and a divided difference.
It never adds a near-critical detuning to one to recover the root.
"""

from math import asin, cos, exp, factorial, log, pi, sin, sqrt
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import beta

alpha = 0.75
b = 1.0 - alpha
L = 2*pi
a = 1/(alpha*(1+alpha**2))
rho = exp(-L)


def integrate(g, lo, hi):
    return quad(g, lo, hi, epsabs=2e-10, epsrel=1e-10, limit=180)[0]


def h(u):
    """F(exp(u))/exp(alpha*u), periodic and bounded away from zero."""
    return 1/alpha - (alpha*cos(u)+sin(u))/(1+alpha**2)


def f(u):
    return exp(alpha*u)*h(u)


# f(u)-f(0) = sum C_j u**j. Explicit zeros avoid cancellation.
C = [0., 0., 0.] + [
    (alpha**(j-1) - ((alpha+1j)**(j-1)).real)/factorial(j)
    for j in range(3, 28)
]


def divdiff(u, v):
    """(f(u)-f(v))/(u-v) by simultaneous Horner evaluation on |u|,|v|<=1."""
    D, H = 0., C[-1]
    for c in C[-2::-1]:
        D, H = H+u*D, c+v*H
    return D


def rel_detuning(t):
    return t*divdiff(t, 0.)/a


def time_to_zero(t):
    return integrate(lambda u: exp(b*u)/h(u), t-L, t)/(1-rho**b)


T0 = time_to_zero(0.)


def delay(n, t):
    """Turning abscissa exp(-L*n+t); t near 0, but not equal to 0."""
    assert n >= 1 and 0 < abs(t) <= .5
    # Subtract the zero-impact integrand in scaled coordinates.
    # Its tail then decays like exp((1-3*alpha)*u).
    ft = f(t)

    def diff(u, gap):
        fu = f(u)
        z = sqrt(gap*(fu+ft))
        return exp(u)*ft**2/(fu*z*(fu+z))

    def inner(s):
        # u=t+|t|*(s/(1-s))**2 simultaneously resolves the square-root
        # turning point and the nearby, increasingly flat, cubic region.
        k = s/(1-s)
        increment = abs(t)*k*k
        u = t+increment
        gap = increment*divdiff(u, t)
        return diff(u, gap)*2*abs(t)*k/(1-s)**2

    split = sqrt((1-t)/abs(t))
    near = integrate(inner, 0., split/(1+split))
    far = integrate(lambda u: diff(u, f(u)-ft), 1., L*n)
    return 2*exp(-b*L*n)*(near+far-time_to_zero(t))


def direct_delay(n, t):
    """Independent integral in log x; for moderately separated roots only."""
    z = -L*n+t
    eps = f(z)
    def integrand(v):
        u = z+v*v
        return 2*v*exp(u)/sqrt((f(u)-eps)*(f(u)+eps))
    return 2*(integrate(integrand, 0., sqrt(-z))-T0)


def arc_remainder(u):
    """exp(u)*(arcsin(a/f(u))-a/f(u))/a, with a stable far tail."""
    z = a/f(u)
    if z < .01:
        rem = z**3*(1/6+z*z*(3/40+z*z*(5/112+z*z*35/1152)))
    else:
        rem = asin(min(1., z))-z
    return exp(u)*rem/a


def mean_bounds(n):
    # Tonelli's identity and T >= T0 - exp(-n*b*L)*T0 on (0,eta_n).
    tail = integrate(arc_remainder, 0., L*n)
    base = pi/(2*a) + tail
    return exp(-n*b*L)*(base-T0), exp(-n*b*L)*(base+T0)


def scaled_width(n, target, sign):
    """Find one level crossing on either side; no global monotonicity assumed."""
    t0 = (6*a)**(1/3)*(2*K[sign]/target)**2*exp(-2*b*L*n)
    assert 2*t0 <= .5
    scale = brentq(lambda z: delay(n, sign*t0*z)-target, .5, 2.,
                   xtol=1e-11, rtol=1e-11)
    t = sign*t0*scale
    assert abs(delay(n,t)-target) < 1e-7
    rel = abs(rel_detuning(t))
    return rel/exp(-6*b*L*n)


K = {1: beta(1/6, .5)/3, -1: (beta(1/3, .5)+beta(1/3, 1/6))/3}
K = {s: v*(6*a)**(1/3)/(a*sqrt(2)) for s, v in K.items()}


def completion_check():
    # Same orbits, two limits. Choose a fixed total deflection theta=2 eps T.
    # In the Jacobi completion these connect distinct angles; in any fixed
    # cumulative window the transverse shift instead tends to zero.
    theta = 1.2
    phi = integrate(lambda u: exp((1+alpha)*u)*h(u), -L,0)/(1-rho**(1+alpha))
    for n in (2,3,4):
        eps_n = a*exp(-alpha*L*n)
        t_star = (6*a)**(1/3)*(2*a*K[1]/theta)**2*exp(-2*L*n)
        def mismatch(k):
            t = k*t_star
            eps = eps_n*(1+rel_detuning(t))
            return eps*(2*T0+delay(n,t))-theta
        k = brentq(mismatch,.5,2.)
        assert abs(mismatch(k))<1e-8
        t = k*t_star
        eps = eps_n*(1+rel_detuning(t))
        T = T0+delay(n,t)/2
        # Action of the half trip = radial momentum integral + eps**2*T.
        # Its difference from Phi(1) is at most eps + eps**2*T.
        def px_integral(u):
            val = f(u)
            return exp(u)*sqrt(max(0.,val**2-eps**2))
        half = integrate(px_integral,-L*n+t,0.)+eps**2*T
        assert abs(half-phi) <= (1+.51*theta)*eps
        assert abs(k-1)<.002
    assert T>1e7
    # Sufficient shortness criterion for the broken radial path at the tip.
    assert 8*phi*T0*rho**2 < theta**2
    print("Turn angle 1.2 fixed: terminal on bounded cumulative windows, "
          "Jacobi half-length approaches %.8f." % phi)


def check():
    # The incoming flux form on x=1 is |p_x| dp_x dp_y delta(H).
    # At H=0 the density in p_y is |p_x|*|dp_x/dH|=1.
    for t in (-.8, -.25, .13, .41, .8):
        assert abs(rel_detuning(t) - (f(t)-a)/a)<1e-13
        assert abs(divdiff(t,t)-exp(alpha*t)*(1-cos(t)))<1e-13
        py = t*a
        def px(H):
            return -sqrt(a*a-py*py+2*H)
        assert abs(px(0.)**2+py*py-a*a)<1e-14
        e = 1e-6
        assert abs(abs(px(0.)*(px(e)-px(-e))/(2*e))-1)<4e-10
    for t in (-.46, .37):
        assert abs(direct_delay(1,t)-delay(1,t))<2e-7
    print("Jacobi shell H=0, incoming flux density 1. T0=%.8f, K-=%.8f, K+=%.8f"
          % (T0,K[-1],K[1]))
    # A fixed shift t misses the narrow layer; a much smaller shift yields
    # an unbounded delay even though every nonzero shift turns in finite time.
    assert abs(delay(12,.3)) < 1e-6
    assert delay(12,exp(-4*b*L*12)) > 1e7
    for target in (.5,2.,7.):
        for sign in (-1,1):
            exact = (2*K[sign]/target)**6
            for n in (7,11,15):
                w = scaled_width(n,target,sign)
                assert abs(w/exact-1) < (.02 if n==7 else 1e-5)
            assert abs(w/exact-1) < 3e-8
        print("Delay %.1f recovered on both sides. Relative critical width scales as eta^2." % target)
    for n in (1,2,4,8):
        lower,upper = mean_bounds(n)
        assert 0 < upper and abs(lower)<=upper and upper < 10*exp(-n*b*L)
        print("Flux cutoff n=%d: mean(T-T0)=% .7g, mean |T-T0| <= %.7g"
              % (n,lower,upper))
    # Uniform measure on (0,eta_n): top shell contributes only its left side.
    q = rho**(6-5*alpha)
    for target in (1.,2.):
        n = 12
        coeff = (2/target)**6*(K[-1]**6+q*K[1]**6)/(1-q)
        sample = scaled_width(n,target,-1)
        for j in (1,2):
            sample += q**j*sum(scaled_width(n+j,target,s) for s in (-1,1))
        assert abs(sample/coeff-1)<2e-6
        print("Scaled flux tail d=%.0f: coefficient %.6g, first three layers agree."
              % (target,coeff))


if __name__ == "__main__":
    check()
    completion_check()
