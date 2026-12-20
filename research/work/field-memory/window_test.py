"""Finite checks of the smooth zero-mode filter on the unit three-sphere.

Only Python's standard library is used.  The rational checks bound radii
and assign residues.  Decimal evaluations of the unsmoothed factors test
normalization and cancellation; they do NOT prove spacetime support or
the infinite-mode assertion.  For n >= 2 smooth mollifiers only multiply
an already zero coefficient.  Never divide by the frequency of mode 1.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from functools import lru_cache
from math import prod

PI = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628034825342117068")
TOL = D("1e-65")


@lru_cache(maxsize=8192)
def trig(x, cosine):
    """Radian Taylor expansion with centered range reduction."""
    x = x.remainder_near(2*PI)
    term = D(1) if cosine else x
    total, j = term, 0 if cosine else 1
    while term:
        j += 2
        term *= -(x*x)/(j*(j-1))
        if total + term == total:
            break
        total += term
    return total


def factors(q, pairs, z):
    """0 represents the singleton; each positive j represents {j,-j}."""
    step = 2*PI/q
    c = trig(step*z, True)
    a = D(1)
    for j in pairs:
        if j == 0:
            a *= step/2 if z == 0 else trig(step*z/2, False)/z
        elif j == 1:
            # Remove BOTH simple zeros at z=+1 and -1.
            a *= (-step*trig(step, False)/2 if abs(z) == 1 else
                  (c-trig(step, True))/(z*z-1))
        else:
            a *= c-trig(step*j, True)
    return a


def smooth_at_one(radius):
    """Even unit-integral bump, infinite convolution of centered uniforms
    of half-width radius/2^j, j=1,2,... . Only needed at spatial n=1.
    The tail bound concerns truncation of the analytic product, not roundoff.
    """
    value, x = D(1), radius
    for _ in range(140):
        x /= 2
        value *= trig(x, False)/x
    assert x*x/18 < D("1e-78") and D("0.95") < value <= 1
    return value


def run(q, S, r, half):
    # r and half are the space radius and time half-width in units of pi.
    assert q >= 3 and q % 2 and 0 < r < 1 and 0 < half < 1
    classes = set(range((q+1)//2))
    assert S < classes and S
    A = classes - S
    S, A = sorted(S), sorted(A)
    residues = lambda group: {sign*j % q for j in group for sign in (-1, 1)}
    sp, tp = residues(S), residues(A)
    assert not (sp & tp) and sp | tp == set(range(q))
    rs, rt = F(len(sp), q), F(len(tp), q)
    # Reserve half the available slack for smooth mollifiers.
    eps = min(r-rs, half-rt)/2
    assert eps > 0 and rs+eps < r and rt+eps < half
    assert rs+rt == 1 and r+half > 1
    rad = PI*eps.numerator/eps.denominator
    ps = lambda z: factors(q, S, z)
    pa = lambda z: factors(q, A, z)
    time = lambda theta: pa((1 + theta*theta).sqrt())
    # An independent off-grid product identity and its removable limit.
    power = 2**((q-1)//2)
    for z in map(D, ["0", "0.217", "1", "-1", "1.615", "4.125", "-12.75"]):
        if z == 0:
            target = -PI
        elif abs(z) == 1:
            target = -PI/2
        else:
            target = trig(PI*z, False)/(z*(z*z-1))
        assert abs(power*ps(z)*pa(z) - target) < TOL
    s1, h0 = ps(D(1)), time(D(0))
    assert s1 != 0 and h0 != 0 and abs(power*s1*h0 + PI/2) < TOL
    # For f(chi)=-k'(chi)/sin(chi), its normalized zonal coefficient is
    # (2*pi/sqrt(2*pi^2))*n*k_hat(n).  h_hat(0)=P_A(1), NOT P_A(0).
    # Integrating h f partial_t phi against (Q+tP)/sqrt(V) returns gain*P.
    k_one = s1*smooth_at_one(rad)
    gain = D(2).sqrt()*k_one*h0
    assert gain != 0
    # Independently normalize the spherically constant solution: its
    # angular velocity is p/sqrt(V), int f dOmega = 2*pi*k_hat(1).
    # Substitute the removable limit of the product for P_S(1)*P_A(1).
    norm = -2*PI * PI / (2*power*(2*PI*PI).sqrt()) * smooth_at_one(rad)
    for p in map(D, ["-2.3", "0", "1.7"]):
        assert abs((gain*p)/norm - p) < TOL
    count_s = count_t = 0
    for n in range(2, 514):
        w = D(n*n-1).sqrt()
        # Actual time evaluation at w, not an integer residue shortcut.
        space, temporal = n*ps(D(n))/s1, time(w)/h0
        if n % q in sp:
            count_s += 1
            assert abs(space) < TOL and abs(temporal) > TOL
        else:
            count_t += 1
            assert abs(temporal) < TOL and abs(space) > TOL
        # Both the position and momentum terms in partial_t phi vanish.
        assert abs(w*space*temporal) < TOL
    assert min(count_s, count_t) > 0 and count_s + count_t == 512
    print(f"{q},{r},{half},{rs},{rt},{eps},{s1:.10f},{h0:.10f},"
          f"{gain:.10f},{count_s},{count_t}")


def main():
    with localcontext() as ctx:
        ctx.prec = 88
        print("q,r/pi,T/(2pi),space_type/pi,time_type/pi,bump_radius/pi,"
              "P_S(1),P_A(1),gain_before_normalization,space_zeros,time_zeros")
        run(11, {1}, F(1,5), F(5,6))
        run(13, {0,2,4,6}, F(14,25), F(12,25))
        run(17, set(range(2,9)), F(5,6), F(1,5))
        print("Three strict windows; checked n=2..513, both signs of the "
              "removable roots, theta=0 momentum gain and product identities.")


if __name__ == "__main__":
    main()
