"""A2, A4-A8. Deterministic checks for the untimed-trajectory proofs.

Only Python's standard library is used. Run with python -B -W error jacobi.py.
Numerical checks are finite examples, not proofs of identifiability.
"""

from math import asin, asinh, cos, isclose, log, sin, sqrt


def close(a, b, tol=1e-10):
    assert isclose(a, b, rel_tol=tol, abs_tol=tol), (a, b)


def energy_from_bend(x, y, p, curvature_numerator, force, potential):
    """Euclidean graph form of A2. p=y', curvature_numerator=y''."""
    fx, fy = force
    return potential + (1+p*p)*(fy-p*fx)/(2*curvature_numerator)


def midpoint_integral(func, left, right, steps=5000):
    width = (right-left)/steps
    return width * sum(func(left+(i+0.5)*width) for i in range(steps))


def check_turns():
    # A4. A vertical flight near a regular turning point.
    g = 10.0
    for u in (.001, .5, 2.0):
        remaining = g*u*u/2
        close(sqrt(2*remaining/g), u)
    for energy in (.01, .5, 1.5):
        tau = midpoint_integral(lambda x: 1/sqrt(x*x+2*energy), 0., 1.)
        close(tau, asinh(1/sqrt(2*energy)), 2e-8)


def check_force():
    # A5. The value of V on the parabola is independent of alpha.
    for alpha in (0., .003, .4, 1.):
        for x in (.13, .55, 1.):
            y = x*x
            d = 1+4*y
            v2 = x*x+2*alpha/d
            ax = x-8*alpha*x/d**2
            ay = 4*y+4*alpha/d**2
            potential = -(x*x+4*y*y)/2
            close(ay, 2*v2+2*x*ax)
            close(v2*d/2+potential, alpha)
            close(energy_from_bend(x, y, 2*x, 2., (ax, ay), potential), alpha)
            # In A4's affine equations a constant shift of V needs the same E shift.
            shifted = energy_from_bend(x, y, 2*x, 2., (ax, ay), potential+7)
            close(shifted, alpha+7)


def graph_rhs(x, state, energy):
    # V=(x^2+4y^2)/2. Nonzero horizontal acceleration except at x=0.
    y, p, _ = state
    ratio = (1+p*p)/(2*energy-x*x-4*y*y)
    return (p, ratio*(-4*y+x*p), sqrt(ratio))


def solve_graph(y, p, energy, h, steps=60):
    """Fourth-order Runge-Kutta in x, for y, y' and elapsed time from x=0."""
    dx = h/steps
    state = (y, p, 0.0)

    def increment(base, change, scale):
        return tuple(v+scale*d for v, d in zip(base, change))

    for j in range(steps):
        x = dx*j
        u = graph_rhs(x, state, energy)
        v = graph_rhs(x+dx/2, increment(state, u, dx/2), energy)
        z = graph_rhs(x+dx/2, increment(state, v, dx/2), energy)
        w = graph_rhs(x+dx, increment(state, z, dx), energy)
        state = tuple(a+dx*(b+2*c+2*d+e)/6 for a, b, c, d, e in zip(state,u,v,z,w))
    return state


def readings(y, p, energy, h):
    ym, _, tm = solve_graph(y, p, energy, -h)
    yp, _, tp = solve_graph(y, p, energy, h)
    return ym, yp, tp-tm


def recover(ym, y, yp, h):
    """Solve for the initial slope and energy from just three ordinates."""
    def equations(p, energy):
        left, right, _ = readings(y, p, energy, h)
        return ((right-left-yp+ym)/(2*h), (right+left-yp-ym)/(h*h))

    p, energy = .5, 1.4
    for _ in range(8):
        a, b = equations(p, energy)
        if max(abs(a),abs(b)) < 1e-11:
            break
        d = 1e-5
        derivatives = []
        for dp, de in ((d, 0.), (0., d)):
            upper = equations(p+dp, energy+de)
            lower = equations(p-dp, energy-de)
            derivatives.append(tuple((u-v)/(2*d) for u, v in zip(upper, lower)))
        (pp, ep), (pe, ee) = derivatives
        det = pp*ee-pe*ep
        assert abs(det) > .1
        p -= (ee*a-pe*b)/det
        energy -= (pp*b-ep*a)/det
    assert max(map(abs, equations(p, energy))) < 1e-9
    return p, energy, readings(y, p, energy, h)[2]


def check_three():
    # Compare to an exact parametrized solution, used only to generate/verify data.
    y0, p0 = .45, .6/1.25
    energy0 = (1.25**2+.6**2)/2+2*y0**2
    values = []
    for h in (.16, .08, .04, .02):
        t = asin(h/1.25)
        ym, yp = (y0*cos(2*t)+direction*.3*sin(2*t) for direction in (-1,1))
        p, energy, tau = recover(ym, y0, yp, h)
        close(p, p0, 2e-8)
        close(energy, energy0, 2e-8)
        close(tau, 2*t, 2e-9)
        delta = h*h*1e-5
        _, perturbed_energy, perturbed_tau = recover(ym+delta, y0-delta, yp+delta, h)
        gain_energy = abs(perturbed_energy-energy)*h*h/delta
        gain_time = abs(perturbed_tau/tau-1)*h*h/delta
        assert .1 < gain_energy < 10 and .1 < gain_time < 10
        values.append((gain_energy, gain_time))
    # Nonzero limits of the scaled sensitivities show the h^-2 amplification.
    assert max(abs(a/b-1) for a,b in zip(values[-2],values[-1])) < .01
    return energy0, values


def check_projectile():
    h, g, b, delta = 1., 10., .4, .005
    vx2 = g*h*h/b
    close(2*h/sqrt(vx2), .4)
    for x in (-1., -.4, 0., .7, 1.):
        y = b*(1-x*x)/2
        close(energy_from_bend(x, y, -b*x, -b, (0., -g), g*y), vx2/2+g*b/2)
    low, high = (2*sqrt((b+sign*4*delta)/g) for sign in (-1,1))
    close(low, .38987, 5e-6)
    close(high, .40988, 5e-6)
    return low, high


def check_endpoints():
    rows = []
    for eta in (0., 1e-2, 1e-4, 1e-8, 1e-12):
        d = 1+3*eta
        energy = 2*eta+18*eta**3/d**2
        for x in (0., .1, .5, .8, 1.):
            y = (x**3+3*eta*x)/d
            slope = 3*(x*x+eta)/d
            second = 6*x/d
            xdot2 = x*x+4*eta
            close(second*xdot2+slope*x, 9*y)
            close(((1+slope*slope)*xdot2-x*x-9*y*y)/2, energy)
            if x > 0:
                inferred = energy_from_bend(x,y,slope,second,(x,9*y),-(x*x+9*y*y)/2)
                close(inferred, energy)
            if x in (0., 1.):
                close(y, x)
        if eta:
            tau = asinh(1/(2*sqrt(eta)))
            assert abs(tau-.5*log(1/eta)) < 2*eta
            rows.append((eta, tau))
    return rows


if __name__ == "__main__":
    check_turns()
    check_force()
    print("A2/A4/A5 energy, regular turns and equal on-path potentials: OK")
    e, sensitivities = check_three()
    print("A6 exact energy", e)
    print("A6 scaled sensitivities (energy, relative time)", sensitivities)
    print("A7 exact uncertainty interval (s)", check_projectile())
    print("A8 eta and time to the same marker", check_endpoints())
