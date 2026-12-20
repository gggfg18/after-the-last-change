"""Finite checks for reset.md (k_B = G = 1). Run python -B -W error reset.py.
The tests check identities and constants. Infinite-horizon claims use the proofs.
"""
from itertools import product
from math import cos, exp, expm1, log, log1p, sin

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import expit


def variation(e):
    """Positive variation, starting at zero, including the first rise."""
    return sum(max(y-x, 0) for x, y in zip((0,)+e, e))


def short_strings():
    # Each segment has constant gap, temperature and rate. Its endpoints can
    # coincide even if the trajectory jumped inside it. Net work is unchanged.
    count = paths = 0
    err = 0.
    assert variation(()) == 0
    for m in range(1, 7):
        states = np.array(list(product((0, 1), repeat=m)))
        previous = np.column_stack((np.zeros(len(states), dtype=int), states[:, :-1]))
        for e in product((0., .25, .75, 1.), repeat=m):
            count += 1
            paths += len(states)
            v = variation(e)
            # One deletion suffices to test the subsequence claim inductively.
            assert all(variation(e[:i]+e[i+1:]) <= v for i in range(m))
            # Independent computations from gap changes and changes of X.
            net = previous @ np.diff((0.,)+e) - e[-1]*states[:, -1]
            assert np.array_equal(net, (previous-states) @ np.asarray(e))
            assert net.max() == v-e[0]
            probs = np.ones(len(states))
            p, mean = 0., 0.
            for i, gap in enumerate(e):
                q = expit(-(1+.35*i)*gap)
                fraction = -expm1(-(.2+.11*i+.3*gap))
                p1 = previous[:, i]*(1-fraction) + q*fraction
                probs *= np.where(states[:, i], p1, 1-p1)
                change = fraction*(q-p)
                mean -= gap*change
                p += change
            assert probs.min() > 0 and abs(probs.sum()-1) < 2e-14
            err = max(err, abs(probs@net-mean))
    assert err < 2e-14
    print(f"B3: {count} gap strings, {paths} endpoint strings, "
          f"exact worst work, max mean error {err:.2e}")


def cooling():
    # Vary T and gamma during contacts. Integrate p and T*sigma by an ODE.
    # Calculate probabilities again by quadrature with the exact damping kernel.
    def T(t):
        return 1/(1+.5*t)

    def D(p):
        return log(2)+p*log(p)+(1-p)*log1p(-p)

    def rate(t, gap):
        return .6+.4*cos(t)+.2*gap

    def exposure(s, t, gap):
        return (.6+.2*gap)*(t-s) + .4*(sin(t)-sin(s))

    schedule = [(0., .9, .25), (1., 2.2, .95), (2.5, 4.8, 0.),
                (5., 6.1, .15), (6.1, 9., 1.)]
    p0 = .13  # Keep logarithms finite for this entropy-production check.
    p, work, entropy, correction, last = p0, 0., 0., 0., 0.
    for a, b, gap in schedule:
        # Isolation changes T*D through T alone. Account for the idle intervals.
        correction += (T(a)-T(last))*D(p)

        def rhs(t, y):
            x = y[0]
            dx = rate(t, gap)*(expit(-gap/T(t))-x)
            dissipation = (T(t)*log((1-x)/x)-gap)*dx
            return dx, dissipation, -.5*T(t)**2*D(x)

        sol = solve_ivp(rhs, (a, b), (p, 0., 0.), method="DOP853",
                        rtol=2e-12, atol=2e-14)
        if not sol.success:
            raise RuntimeError(sol.message)
        pend, tsigma, td = sol.y[:, -1]
        damped = lambda t: (rate(t, gap)*expit(-gap/T(t))
                            * exp(-exposure(t, b, gap)))
        p_new = p*exp(-exposure(a, b, gap)) + quad(damped, a, b, epsabs=1e-13)[0]
        assert abs(p_new-pend) < 3e-12 and tsigma >= -1e-14
        work -= gap*(p_new-p)
        entropy += tsigma
        correction += td
        p, last = p_new, b
    identity = entropy + T(last)*D(p) - T(0)*D(p0) - correction
    assert abs(work-identity) < 1e-11
    print(f"B2: cooling mean work {work:.10f}, "
          f"integral T*sigma {entropy:.10f}, identity error {abs(work-identity):.2e}")


def scan():
    # Within each scan use units of w/(4N) for gaps. A window's center
    # has integer coordinate 4N+4j+2, 0<=j<N, and half-width 1.
    tested = 0
    for k in (2, 3, 4):
        N = 2**k
        for mask in range(1, 1 << N):
            tested += 1
            # Minimum rise between first and last touched windows, allowing
            # contact right on a boundary for a conservative lower bound.
            first = (mask & -mask).bit_length()-1
            last = mask.bit_length()-1
            rise = max(0, (4*last+2-1)-(4*first+2+1))
            # m/N^2 <= 1/N^2 + 2*rise/(4N^2).
            assert 2*(mask.bit_count()-1) <= rise

    def triangle(x):
        return max(0., 1-abs(2*x-1))

    area = quad(triangle, 0., 1., points=[.5])[0]
    assert abs(4*.5*area-1) < 1e-14
    # Following every center gives exposure 1 each epoch. Finite total
    # positive variation, by contrast, bounds total high-band exposure.
    full_variation = full_exposure = partial_variation = partial_exposure = 0.
    full_last = partial_last = baseline = heat_bound = 0.
    rng = np.random.default_rng(3412)
    for k in range(2, 11):
        N = R = 2**k
        w = 1/N
        centers = w + (np.arange(N)+.5)*w/N
        assert centers[0]-w/(4*N) > 2**(-2*(k+.5))
        assert centers[-1]+w/(4*N) < 2*w <= 1.
        pulse = 4*area/(2*R*N)
        epoch = np.tile(centers, R)
        rise = np.maximum(np.diff(epoch, prepend=full_last), 0).sum()
        assert abs(rise - (max(0., centers[0]-full_last)
                           + R*(centers[-1]-centers[0]))) < 1e-13
        assert rise >= 1-1/N
        full_last = epoch[-1]
        full_variation += rise
        full_exposure += pulse*len(epoch)
        heat_bound += 2*w*pulse*len(epoch)
        baseline += 1/N
        chosen = epoch[rng.random(len(epoch)) < 3/N]
        if len(chosen):
            partial_variation += np.maximum(np.diff(chosen, prepend=partial_last), 0).sum()
            partial_last = chosen[-1]
            partial_exposure += len(chosen)*pulse
        assert partial_exposure <= baseline+2*partial_variation+1e-13
    assert abs(full_exposure-9.) < 1e-13 and heat_bound < 1.
    print(f"B4: {tested} scan subsets, {full_exposure:.0f} full epochs, "
          f"V+={full_variation:.8f}, mean absolute heat bound={heat_bound:.8f}")


if __name__ == "__main__":
    short_strings()
    cooling()
    scan()
    print("All numerical checks passed.")

