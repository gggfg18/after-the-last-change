"""J. Independent short integrations with and without the receiving spring.

The two Cartesian axes are radial/tangential at Q(0) and FIXED thereafter.
All displacements and velocities are stored in units w0=exp(-x0); forces
also in units w0. This makes a nonzero displacement easy to resolve.
No long-time winding or information storage is inferred from these runs.
"""
from math import atan2, cos, exp, log1p, sin, sqrt, tanh
import numpy as np
from scipy.integrate import solve_ivp

A, MU, LAM = .95, .12, 3.
X0, D0, C = 21., .31, .25
R0, W = 1+1/X0, exp(-X0)
ETA = .02
S = .25
M, ELL = 1/A, sqrt(3-2/A**2)
LOW = ELL*tanh(ELL*S)


def potential(f):
    """Compute U/w0 and its Cartesian gradient in the initial fixed frame."""
    a, b = R0+W*f[0], W*f[1]
    rho = sqrt(a*a+b*b)
    # Stable radius and phase increments even for tiny displacements.
    dr = W*(2*R0*f[0]+W*(f@f))/(rho+R0)
    dx = -X0**2*dr/(1+X0*dr)
    x = X0+dx
    delta = -D0/X0+atan2(b, a)-log1p(dx/X0)
    F = C/x**2+2*sin(delta/2)**2
    gr = x*x*(F+2*C/x**3+sin(delta)/x)
    gt = sin(delta)/rho
    grad = exp(-dx)*np.array([a*gr-b*gt, b*gr+a*gt])/rho
    return exp(-dx)*F, grad, -delta*x, dx


def initial():
    U, G, _, _ = potential(np.zeros(2))
    y = 1/(3*M)
    v = -y*G/2
    E = W*U+2*W**2*(v@v)
    p = sqrt(6/A**2-2*LAM-3*(MU/A)**2-2*E)
    init = np.r_[0., 0., MU, 0., 0., y, np.zeros(4), 2*v, np.zeros(2), 2*v@v, 0.]
    return p, init


def split(state, mean):
    a, b, va, vb = state[6:14].reshape(4, 2)
    if mean:
        return a+b/2, a-b/2, va+vb/2, va-vb/2
    return a, b, va, vb


def lyap(H, D, Dp, G, k):
    # V/w0^2 and the claimed derivative in the same fixed units.
    pos, vel, cross = D@D, Dp@Dp, D@Dp
    V = .5*vel+k*pos+ETA*cross
    Vp = (-(3*H-ETA)*vel-2*ETA*k*pos-3*ETA*H*cross
          -(Dp+ETA*D)@G)
    return V, Vp


def trial(k, mean):
    p, init = initial()
    if mean:
        init[12:14] = init[10:12]
        init[10:12] *= .5

    def rhs(s, Y):
        u, H, z, zs, phi, y = Y[:6]
        q, m, v, j = split(Y, mean)
        U, G, _, _ = potential(q)
        D, Dp = q-m, v-j
        if mean:
            Qp = Y[10:12]
            v2 = 2*(Qp@Qp)+(Dp@Dp)/2
            deriv = [*Qp, *Dp, *(-3*H*Qp-G/2), *(-3*H*Dp-2*k*D-G)]
        else:
            v2 = v@v+j@j
            deriv = [*v, *j, *(-3*H*v-G-k*D), *(-3*H*j+k*D)]
        P = p*exp(-3*u)
        pot = W*U+.5*k*W**2*(D@D)
        dH = (LAM+pot-P*P-zs*zs-W**2*v2)/3-H*H
        _, Vp = lyap(H, D, Dp, G, k)
        return [H, dH, zs, -3*H*zs-3*z*exp(-2*u)/A**2,
                P, 1-3*H*y, *deriv, Vp, 3*H*v2]

    grid = np.linspace(0., 18., 361)
    out = solve_ivp(rhs, (0., 18.), init, t_eval=grid, method='DOP853',
                    max_step=.065, rtol=2.e-13, atol=2.e-15)
    assert out.success
    rows, worst = [], np.zeros(5)
    for s, Y in zip(grid, out.y.T):
        u, H, z, zs, phi, y = Y[:6]
        q, m, v, j = split(Y, mean)
        U, G, _, _ = potential(q)
        D, Dp = q-m, v-j
        Q, Qp = (q+m)/2, (v+j)/2
        _, Gbar, d, dx = potential(Q)
        R = Qp+y*Gbar/2
        assert .125 < d < .5 and abs(dx) < 1.
        if s == 0:
            assert np.linalg.norm(R) == 0 and np.linalg.norm(j) == 0
        assert H >= ELL*tanh(ELL*s)-1.e-12 and H <= M
        assert 1/(3*M)-1.e-13 <= y <= 1/(3*LOW)
        P = p*exp(-3*u)
        curv = exp(-2*u)/A**2
        # Couple both kinetic energies and the full potential to gravity.
        Epair = W*U+.5*W**2*(v@v+j@j+k*(D@D))
        E = Epair+.5*(P*P+zs*zs+3*curv*z*z)
        constraint = 3*(H*H+curv)-LAM-E
        V, Vp = lyap(H, D, Dp, G, k)
        dv, dj = -3*H*v-G-k*D, -3*H*j+k*D
        differentiated = (Dp+ETA*D)@(dv-dj)+(2*k*D+ETA*Dp)@Dp
        # Differential energy identity, with all terms divided by w0^2.
        diss = v@dv+j@dj+v@G+k*(D@Dp)+3*H*(v@v+j@j)
        if s == 0:
            Einit = Epair
        if k:
            assert V >= .2*(Dp@Dp+k*(D@D))
            if s >= S:
                assert (3*H-ETA)*2*ETA*k > (1.5*ETA*H)**2
        else:
            assert np.linalg.norm(j) < 2.e-13
        worst = np.maximum(worst, np.abs([constraint, Vp-differentiated,
                           V-Y[14], diss, (Epair+W**2*Y[15])/Einit-1]))
        rows.append(np.r_[q, m, v, j, R, Y[:6]])
    assert np.max(worst) < 3.e-11, worst
    return np.array(rows), worst


def main():
    ref = None
    for k in (0., .5, 2.):
        primary, a = trial(k, False)
        reduced, b = trial(k, True)
        discrepancy = np.max(abs(primary-reduced))
        assert discrepancy < 2.e-11
        worst = np.maximum(a, b)
        # Only the driving field has initial velocity.
        # Compare its late speed and displacement with coupled solutions.
        speed = np.linalg.norm(primary[-1, 6:8])
        moved = np.linalg.norm(primary[-1, 2:4])
        if k == 0.:
            ref = moved
            assert moved == 0. and speed < 1.e-16
        else:
            assert speed > 1.e-4 and moved > 3*ref
        print("J: k=%g; two formulations %.2g, constraint %.2g,"
              " Lyapunov derivative %.2g, integral %.2g, energy %.2g"
              % (k, discrepancy, *worst[:3], max(worst[3:])))
        print("J: k=%g; s=18, |m-m0|=%.6g, |m'|=%.6g (physical units)"
              % (k, W*moved, W*speed))


if __name__ == "__main__":
    main()
