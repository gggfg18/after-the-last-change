"""Chapter E. Dynamical two-window comparator including all gravitational sources.

The thresholds are tested on a finite grid, not asserted uniformly from
floating-point samples. Lambda=3 (L=1). No script output files are needed.
"""
from math import exp, sqrt
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
import numpy as np

A, MU, DMAX, R = .9, .1, .6, .3
P0 = sqrt(6/A**2-6-3*(MU/A)**2-DMAX**2)
CENTRES, WIDTH = (.18, .57), .085
LAMBDA = .004                 # coupling lambda, not the cosmological constant
D_SMALL, D_LARGE = .15, .45
T = 3.


def bump(phi, centre):
    u = (phi-centre)/WIDTH
    b = 1.-u*u
    if b <= 0.:
        return 0., 0.
    val = exp(1.-1./b)
    return val, val*(-2*u/(WIDTH*b*b))


def packet(phi, X, M, scales):
    b1, k1 = bump(phi, CENTRES[0])
    b2, k2 = bump(phi, CENTRES[1])
    z1, z2 = M+X, M-X
    c1, c2 = scales
    j1, j2 = c1*b1*z1, c2*b2*z2
    U = .5*(j1*z1+j2*z2)
    return U, .5*(c1*k1*z1*z1+c2*k2*z2*z2), j1-j2, j1+j2


def tail(y):
    # Once windows have closed, integrate x=1/a to 0 as in B3.
    # Q2 is the squared total comoving homogeneous charge.
    a, H, z, w, phi, P, X, V, Y, Z, M, N, loss = y
    Q2 = a**6*(P*P+V*V+Z*Z+N*N)
    g = a**3*w+3*a*z

    def rhs(x, vec):
        f, g, J = vec
        rate = x*g-3*f
        D = f*f/2-1+(x*x*rate*rate+Q2*x**4)/6
        h = sqrt(1.+x*x*D)
        return -x*rate/h, -3*(D*f/(h+1.)+rate)/h, -x*x/h

    out = solve_ivp(rhs, (1./a, 0.), (z, g, 0.),
                    method='DOP853', rtol=5.e-13, atol=5.e-16)
    assert out.success
    return a**3*out.y[2, -1]


def run(offset, D, scales, end=T, step=.045):
    init = [A, 0., MU, 0., 0., P0, offset, D, 0.,
            sqrt(DMAX**2-D**2), 0., 0., 0.]

    def rhs(s, y):
        a, H, z, w, phi, P, X, V, Y, Z, M, N, loss = y
        U, Up, Ux, Um = packet(phi, X, M, scales)
        K = P*P+V*V+Z*Z+N*N+w*w
        return [a*H, 1.+(U-K)/3-H*H, w, -3*(H*w+z/a**2),
                P, -3*H*P-Up, V, -3*H*V-Ux, Z, -3*H*Z, N, -3*H*N-Um,
                3*H*(K+(z/a)**2)]

    out = solve_ivp(rhs, (0., end), init, method='DOP853', dense_output=True,
                    rtol=6.e-12, atol=1.e-14, max_step=step)
    assert out.success
    a, H, z, w, phi, P, X, V, Y, Z, M, N, loss = out.y
    assert np.min(P) > 0. and phi[-1] > CENTRES[1]+WIDTH
    assert np.all(np.diff(phi) > 0.)
    U = np.array([packet(f, x, m, scales)[0] for f, x, m in zip(phi, X, M)])
    E = U+.5*(P*P+V*V+Z*Z+N*N+w*w+3*(z/a)**2)
    con = np.max(abs(3*(H*H+a**-2)-3-E))
    eng = np.max(abs(E+loss-E[0]))
    assert max(con, eng) < 2.e-9
    assert np.max(abs(Z*a**3-init[9]*A**3)) < 1.e-10
    W = tail(out.y[:, -1])
    return out.sol, phi[-1]+P[-1]*W, M[-1]+N[-1]*W, max(con, eng)


def calibrate():
    ref, phi_end, _, _ = run(0., 0., (0., 0.))
    norms, means = [], []
    for c in CENTRES:
        bounds = [brentq(lambda t: ref(t)[4]-target, 0., T)
                  for target in (c-WIDTH, c+WIDTH)]

        def kernel(s):
            phi, P = ref(s)[4:6]
            return (phi_end-phi)/P*bump(phi, c)[0]

        def integral(fn):
            return quad(fn, *bounds, epsabs=5.e-13, epsrel=1.e-11)[0]

        val = integral(kernel)
        norms.append(val)
        means.append(integral(lambda s: kernel(s)*ref(s)[4])/val)
    gain = (means[1]-means[0])/P0
    assert gain > 0.
    return np.array(norms), gain, means, phi_end


def main():
    norms, gain, means, phi_end = calibrate()
    tau = LAMBDA*gain*(D_LARGE+D_SMALL)/2.
    eps = LAMBDA*gain*(D_LARGE-D_SMALL)/8.
    print("E: p=%.10f phi_ref_inf=%.10f" % (P0, phi_end))
    print("E: Z1,Z2=%.10f %.10f mean1,mean2=%.10f %.10f" %
          (*norms, *means))
    print("E: gain=%.10f thresholds=+/-%.10f eps=%.10f" % (gain, tau, eps))
    Ds = (-.60, -.45, -.15, 0., .15, .45, .60)
    errors = np.zeros(3)
    print("E: M_inf by D", *Ds)
    for offset in (-R, 0., R):
        row = []
        for D in Ds:
            sol, _, reading, residual = run(offset, D, LAMBDA/norms)
            row.append(reading)
            errors = np.maximum(errors, (abs(reading-LAMBDA*gain*D),
                                         abs(sol(T)[10]-reading), residual))
            assert abs(reading-LAMBDA*gain*D) < eps
            assert abs(sol(T)[10]-reading) < eps
            if abs(D) <= D_SMALL:
                assert max(abs(sol(T)[10]), abs(reading))+eps < tau
            else:
                assert min(np.sign(D)*sol(T)[10], np.sign(D)*reading)-eps > tau
        print("E: x0=%+.1f" % offset, " ".join("%+.10f" % m for m in row))
    print("E: max linear, T=3 tail, constraint/energy errors", *errors)
    # Same physics, later handoff, tighter mesh.
    scaled = []
    for strength in (LAMBDA, LAMBDA/2., LAMBDA/4.):
        sol, _, m, _ = run(R, DMAX, strength/norms)
        scaled.append(abs(m/strength-gain*DMAX))
        if strength == LAMBDA:
            later = run(R, DMAX, strength/norms, end=4., step=.015)
            assert abs(later[2]-m) < 1.e-10
            m1, m2 = (sol(s)[10] for s in (.45, T))
            assert m1 < 0 < m2
            print("E: x0=.3 D=.6 M(.45), M(3), M_inf", m1, m2, m)
    print("E: rescaled errors on halving lambda", *scaled)
    assert np.max(np.abs(np.array(scaled[1:])/scaled[:-1]-.5)) < .05


if __name__ == "__main__":
    main()
