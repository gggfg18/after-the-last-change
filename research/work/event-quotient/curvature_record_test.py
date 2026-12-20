"""Independent finite checks of G3-G8 and J's distinct algebraic-field theory.

All equations here use Lambda_eff=1.  Neither numerical conservation nor finite
time integration establishes global maximality, smooth gluing, or observability.
"""
from fractions import Fraction as F
from itertools import permutations
from math import pi, sqrt, tanh
import numpy as np
from scipy.integrate import solve_ivp, quad
from scipy.optimize import brentq
from scipy.special import roots_legendre


def close(a, b, tol=2e-10):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


# G.  Evaluate C/Omega directly as sum e_i wedge T^i in the spatial coframe.
EPS = np.zeros((3, 3, 3))
for i, j, k in permutations(range(3)):
    EPS[i, j, k] = (j-i)*(k-i)*(k-j)/2
N, W = roots_legendre(240)
N = (N+1)/2
W = W/2
F1, F2 = np.exp(-1/N), np.exp(-1/(1-N))
SIG = F1/(F1+F2)
DSIG = SIG*(1-SIG)*(N**-2+(1-N)**-2)


def stage(b, q, dq, width, p, A):
    assert np.all(q >= 0) and np.all(q < p*p)
    beta = np.sqrt(3*b*b-q/2)
    B = b[:, None, None]*np.eye(3)+beta[:, None, None]*np.diag([1., -1., 0.])
    v = np.sqrt(q)[:, None]*np.array([1., 0., 0.])
    qv = np.sum(v*v, axis=1)
    close(B.trace(axis1=1, axis2=2)**2-(B@B).trace(axis1=1, axis2=2), qv)
    c = np.einsum('ijk,ilj,nkl->n', EPS, EPS, B)
    close(c, -6*b)
    # Independent orientation check by integration by parts on the closed loop
    # is done below. Width converts derivatives and the integration element.
    local = np.dot(W*width, c*(dq/width))
    return 2*pi*pi*A**3*local


def loop(A, p, u, w, orient, widths):
    b0, q0 = .36, .08
    assert u < b0 and 0 < w < q0 and q0+w < min(6*(b0-u)**2, p*p)
    theta = 2*pi*orient*SIG
    dtheta = 2*pi*orient*DSIG
    b, q = b0+u*np.cos(theta), q0+w*np.sin(theta)
    dq, db = w*np.cos(theta)*dtheta, -u*np.sin(theta)*dtheta
    mid = stage(b, q, dq, widths[1], p, A)
    tails = []
    for a, da, width in [(SIG, DSIG, widths[0]), (1-SIG, -DSIG, widths[2])]:
        tails.append(stage((b0+u)*a, q0*a*a, 2*q0*a*da, width, p, A))
    close(tails[0]+tails[1], 0)
    volume = 2*pi*pi*A**3
    close(mid/volume, 6*np.dot(W, q*db))
    total = tails[0]+mid+tails[1]
    close(total, -6*orient*pi*u*w*volume)
    return total


def receiver(A, p, M):
    lam, rho = .2, .07
    assert 0 < lam < 1/3 and lam**2/2 < rho < 1
    # Evolve the old FLRW fields and use the equation P*Y'=lambda*g(P^2)tanh(M).
    def rhs(s, state):
        a, da, phi, P, Y = state
        g = P*P/(1+P**4)
        return da, a*(1-P*P)/3, P, -3*da*P/a, lam*g*tanh(M)/P
    sol = solve_ivp(rhs, (0, 6), (A, 0, 0, p, 0), method="DOP853",
                    dense_output=True, atol=2e-14, rtol=2e-13)
    assert sol.success
    a, da, phi, P, Y = sol.sol(np.linspace(0, 6, 301))
    assert np.min(P*p)>0
    close(a**3*P, p*A**3, 1e-8)
    close(3*((da/a)**2+a**-2), 1+P**2/2)
    if M:
        assert np.all(np.diff(Y)*p*M>0)
    else:
        close(Y, 0.)
    def independent(s):
        Pc = p*(A/sol.sol(s)[0])**3
        return Pc/(1+Pc**4)
    close(Y[-1], lam*tanh(M)*quad(independent, 0, 6, epsabs=1e-12)[0])
    return Y[-1]


def records():
    u, w = .09, .03
    for A in [1.48, 1.56, 1.66]:
        for sign in [-1,1]:
            p = sign*sqrt(6/A**2-2)
            flux = p*2*pi*pi*A**3
            for kap in [-.7, 1.1]:
                def read(x, direction, lengths):
                    integral = loop(A, p, x, w, direction, lengths)
                    change = kap*integral/flux
                    close(change, -6*kap*direction*pi*x*w/p)
                    # Add the same shift on both slices.
                    old = 4.3
                    close(((old+change)*flux)/flux-(old*flux)/flux, change)
                    return change
                ordinary = (.8, 2., 1.)
                forward = read(u, 1, ordinary)
                backward = read(u, -1, ordinary)
                close(forward, -backward)
                close(read(u, 1, (.02, 50., .25)), forward)
                # u(y)=u+.02*z, z a height coordinate on the unit 3-sphere.
                dz = .01
                dM = (read(u+.02*dz, 1, ordinary)-read(u-.02*dz, 1, ordinary))/(2*dz)
                close(dM, -6*kap*pi*w*.02/p)
                assert (dM/A)**2 > 0
                close(receiver(A, p, forward), -receiver(A, p, backward))
            close(receiver(A,p,0.),0.)
    print("G: 60 full loops, two orientations and stretched stages, 30 receiver solutions")


# J. The independent algebraic auxiliary field Q has no derivative term.
def U(x):
    return 7*x**2-10*x**3+4*x**4


def dU(x):
    return 14*x-30*x*x+16*x**3


def ddU(x):
    return 14-60*x+48*x**2


def critical_points():
    roots = [F(0), F(7,8), F(1)]
    assert [dU(x) for x in roots] == [0]*3
    assert [U(x) for x in roots] == [0, F(1029,1024), 1]
    assert [ddU(x) for x in roots] == [14, F(-7,4), 2]
    close(np.sort(np.roots([16, -30, 14, 0])), np.array(roots, float))
    for x in roots:
        path = float(x)*SIG
        # Vary the potential density itself via complex steps.  The coframe
        # diag(N,1,1,1) has rank 3 at N=0; its only nonzero minor there
        # occurs in the lapse variation.  Rank loss alone does not remove it.
        step = 1e-23j
        def density(N, phi, field):
            return N*phi*phi*U(field)
        def deriv(N, phi, field):
            return np.array([density(N+step,phi,field), density(N,phi+step,field),
                             density(N,phi,field+step)]).imag/step.imag
        close(deriv(0.,0.,path),0.)
        close(deriv(0.,1.,path)[0],U(path))
        close(deriv(1.,.3,float(x)),[.09*float(U(x)),.6*float(U(x)),0.])
        if x:
            assert np.max(abs(dU(path))) > .1
    print("J: rational roots 0, 7/8, 1; U=0, 1029/1024, 1; U''=14, -7/4, 2")
    return [float(x) for x in roots]


def curvature(A, p, eps, q):
    k = eps*U(q)
    def rhs(s, X):
        a, da, phi, P = X
        return da, a*(1+k*phi**2-P**2)/3, P, -3*(da/a)*P-2*k*phi
    def independent(s, X):
        u, H, phi, P = X
        return H, np.exp(-2*u)-P*P/2, P, -3*H*P-2*k*phi
    def integrate(fn, X):
        sol = solve_ivp(fn,(0.,6.),X,method="DOP853",dense_output=True,
                        rtol=2e-13, atol=2e-14)
        assert sol.success
        return sol.sol
    f = integrate(rhs, (A,0,0,p))
    h = integrate(independent, (np.log(A),0,0,p))
    grid = np.linspace(0.,6.,481)
    a, da, phi, P = f(grid)
    H = da/a
    close(h(grid), np.array([np.log(a), H, phi, P]))
    E = P**2/2+k*phi**2
    close(3*(H**2+a**-2), 1+E)
    assert np.max(np.diff(E)) < 1e-10 and np.min(H[1:])>0
    assert np.min(a-A*np.cosh(sqrt((1-p*p)/3)*grid)) > -1e-10
    # R_geom comes from H', H and spatial curvature in the second system.
    u2,H2,phi2,P2 = h(grid)
    geom = 6*(independent(grid, h(grid))[1]+2*H2**2+np.exp(-2*u2))
    close(geom+P**2-4,4*k*phi**2)
    close(eps*phi**2*dU(q),0.)
    # Compare at the same *field value*, never at equal labels.
    target = p/20
    assert np.min(p*f(np.linspace(0,.1,41))[3])>0
    s = brentq(lambda x: f(x)[2]-target,0,.1,xtol=1e-14)
    a,da,phi,P = f(s)
    dd = rhs(s,f(s))[1]
    invariant = 6*(dd/a+(da*da+1)/(a*a))+P*P
    close(invariant,4+4*k*target*target)
    return invariant


def compare():
    roots = critical_points()
    for A in [1.48,1.56,1.66]:
        for sign in [-1,1]:
            p = sign*sqrt(6/A**2-2)
            for eps in [.1, 1., 5.]:
                a,b,c = [curvature(A,p,eps,q) for q in roots]
                assert b>c>a
                close(c-a,4*eps*(p/20)**2)
                close((b-a)/(c-a),1029/1024,1e-9)
    print("J: 54 branches in two ODE representations, 481 slices each;")
    print("   paired curvature order at the first common phi=p/20: Q=7/8 > 1 > 0")


if __name__=="__main__":
    records()
    compare()
