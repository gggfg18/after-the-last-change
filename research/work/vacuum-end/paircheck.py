"""Recheck the three late FLRW solutions with one fixed two-field potential.

Run with Python, NumPy and SciPy.  Units c=hbar=k_B=1.  The tests use
separated arguments (the distributional extension is an analytic argument).
No input files, network, random numbers or output files are needed.
"""
from math import factorial
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq

h, kappa, k = 1., .01, 1.7  # k=2*pi*theta for B; A and C have theta=0.
A0 = 1/(960*np.pi**2)
C0 = 3/kappa - 2*A0*h**2
Lambda = 3*h*h-kappa*A0*h**4
errors = {}


def verify(key, actual, expected, tol=2e-10):
    err = np.max(np.abs(np.asarray(actual)-expected) / np.maximum(1., np.abs(expected)))
    errors[key] = max(float(err), errors.get(key, 0.))
    assert err < tol, (key, err, actual, expected)


def derivative(fun, center, radius, order=1):
    """Cauchy integral on a circle, using the periodic trapezoidal rule."""
    z = np.exp(2j*np.pi*np.arange(64)/64)
    return factorial(order)*np.mean(fun(center+radius*z)*z**(-order))/radius**order


def geometry(case, t):
    if case == 'A':
        a = np.exp(h*t)
        return a, -1/(h*a), h+0*t, 0*t
    if case == 'B':
        a = k/h*np.sinh(h*t)
        return a, np.log(np.tanh(h*t/2))/k, h/np.tanh(h*t), (k/a)**2
    a = np.sinh(h*t/2)**2
    return a, -2/(h*np.tanh(h*t/2)), h/np.tanh(h*t/2), 0*t


def field_slope(n, u):
    # u is the signed square root of H^2-h^2 on the active trajectory.
    d = 3 if n == 2 else 1
    return 2*np.sqrt((C0-2*d*A0*u*u)/(3*n*(h*h+u*u)))


def potential(n, u):
    if n == 2:
        return 2*C0*u*u/3-A0*u**4
    return 5*C0*u*u/6-2*A0*u**4/3


def force(n, u):
    # dV/d(field) with the canonical kinetic term.
    numerator = 4*C0*u/3-4*A0*u**3 if n == 2 else 5*C0*u/3-8*A0*u**3/3
    return numerator/field_slope(n, u)


def exact(case, t):
    # State = (u_phi,v_phi,u_psi,v_psi,Y), v denotes canonical velocity.
    _, _, H, Y = geometry(case, t)
    x = [0*t]*4+[Y]
    if case != 'A':
        n, j = (2, 0) if case == 'B' else (1, 2)
        u = h/np.sinh(n*h*t/2)
        x[j:j+2] = [u, -n*H*u*field_slope(n, u)/2]
    return np.array(x)


def h_of(x):
    u, v, w, z, Y = x
    rho = (v*v+z*z)/2+potential(2, u)+potential(1, w)+2*A0*Y*Y
    D = Lambda+kappa*rho
    return np.sqrt(2*D/(3+np.sqrt(9-4*kappa*A0*D)))


def rhs(t, x):
    u, v, w, z, Y = x
    H = h_of(x)
    return np.array([v/field_slope(2, u), -3*H*v-force(2, u),
                     z/field_slope(1, w), -3*H*z-force(1, w), -2*H*Y])


def gravity(case):
    times = np.linspace(1.5, 6., 19)
    for t in times:
        a, eta, H, Y = geometry(case, t)
        Ht = derivative(lambda q: geometry(case, q)[2], t, .125)
        verify('H from scale factor', derivative(lambda q: geometry(case, q)[0], t, .125)/a, H)
        verify('conformal clock', a*derivative(lambda q: geometry(case, q)[1], t, .125), 1.)
        dn = {'A': 0, 'B': 1, 'C': .5}[case]
        verify('H dot', Ht, -dn*(H**2-h*h))
        verify('stationary invariant', H**2+2*Ht+Y, h*h)
        R = 6*(2*H**2+Ht)
        ricci_sq = 9*(H**2+Ht)**2+3*(3*H**2+Ht)**2
        trace = (ricci_sq-R**2/3)/(2880*np.pi**2)
        rho_q = A0*H**4+((k/(2*np.pi*a))**4*np.pi**2/30 if case == 'B' else 0)
        p_q = (trace+rho_q)/3

        def qr(q):
            _, _, HH, UU = geometry(case, q)
            return A0*(HH**4+2*UU**2)

        verify('quantum conservation / A0', derivative(qr, t, .125)/A0, -3*H*(rho_q+p_q)/A0)
        state = exact(case, t)
        u, v, w, z, Y0 = state
        kinetic = (v*v+z*z)/2
        V = potential(2, u)+potential(1, w)
        Z = H*H-h*h
        verify('scalar density', kinetic+V, C0*Z-(3 if case=='B' else 1)*A0*Z**2)
        verify('Friedmann', 3*H*H, Lambda+kappa*(rho_q+kinetic+V))
        verify('Raychaudhuri', -2*Ht, kappa*(2*kinetic+rho_q+p_q))
        verify('both fields and radiation', np.array([
            derivative(lambda q: exact(case, q)[j], t, .125) for j in range(5)
        ]), rhs(t, state))
    out = solve_ivp(rhs, (times[0], times[-1]), exact(case, times[0]), t_eval=times,
                    method='DOP853', rtol=2e-12, atol=1e-14)
    assert out.success
    verify('independent ODE integration', out.y, exact(case, times))


def observables(case):
    # The full two-point kernel uses the difference of two coth terms at
    # nonzero separation, independent of the derivative identities being tested.
    def W(t, t2, r=None):
        a, eta, _, _ = geometry(case, t)
        b, eta2, _, _ = geometry(case, t2)
        q = eta-eta2
        if case != 'B':
            S = 1/q**2 if r is None else 1/(q*q-r*r)
        elif r is None:
            S = (k/(2*np.sinh(k*q/2)))**2
        else:
            S = k/(4*r)*(1/np.tanh(k*(q-r)/2)-1/np.tanh(k*(q+r)/2))
        return -S/(4*np.pi**2*a*b)

    for t1, t2 in [(1.5, 2.), (2.3, 1.7), (1.8, 3.2), (3.6, 4.4), (5.6, 4.7)]:
        for shift in [0., -.023j]:
            t = t1 + shift
            a, eta, H, Y = geometry(case, t)
            b, eta2, _, Y2 = geometry(case, t2)
            Q = (h/(2*np.sinh(h*(t-t2)/2)))**2
            F = W(t, t2)
            verify('point covariance relative', -4*np.pi**2*F/Q, 1.)
            F_r2 = derivative(lambda r: W(t, t2, r), 0., .24*abs(eta-eta2), 2)
            G = -F_r2/(a*b)
            yy = k**2/(a*b) if case=='B' else 0.
            verify('gradient relative', 2*np.pi**2*G/(Q*Q), 1+yy/(6*Q))
            F_t = derivative(lambda q: W(q, t2), t, .145)
            F_tt = derivative(lambda q: W(q, t2), t, .145, 2)
            Ht = derivative(lambda q: geometry(case, q)[2], t, .145)
            spatial_hessian_trace = 3*F_r2/a**2-3*H*F_t
            verify('covariant Hessian trace / W', (spatial_hessian_trace-F_tt)/F, 2*H**2+Ht)


def stability():
    # Evaluate the potential as a function of the actual canonical field,
    # inverting its integral before taking second differences.
    for n, target in [(2, 2*h*h), (1, 1.25*h*h)]:
        def V(phi):
            u = brentq(lambda q: quad(lambda x: field_slope(n, x), 0., q)[0]-phi,
                       -1., 1., xtol=1e-18)
            return potential(n, u)
        def curvature(e):
            return (V(e)+V(-e)-2*V(0.))/e**2
        verify('canonical masses squared', (4*curvature(.005)-curvature(.01))/3, target)
    zero = np.zeros(5)
    verify('fixed point', rhs(0., zero), zero)
    jac = np.column_stack([rhs(0., 1j*1e-18*e).imag/1e-18 for e in np.eye(5)])
    eig = np.sort(np.linalg.eigvals(jac))
    verify('homogeneous eigenvalues', eig, np.array([-2.5, -2., -2., -1., -.5])*h)
    print('eigenvalues / h:', eig/h)


if __name__ == '__main__':
    for label in 'ABC':
        gravity(label)
        observables(label)
    stability()
    print('A/B/C maximum scaled errors (denominator max(1, abs(reference)))')
    for name, err in errors.items():
        print('%-36s %.3e' % (name, err))
