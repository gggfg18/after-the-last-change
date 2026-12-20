"""Model checks for field-clock.md. No file writes. Python 3 + NumPy + SciPy."""
from math import exp, log, sqrt, tanh, cosh
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.special import expn


def integral(fun, lo, hi):
    value, err = quad(fun, lo, hi, epsabs=2e-12, epsrel=2e-12, limit=250)
    assert err < 2e-10 * max(1., abs(value)), (value, err)
    return value


def parabola(t):
    # Returns F,F_dot,F_ddot,phi,phi_dot,phi_ddot,V,V_phi for Z=1.
    m2, v = 2.2, 0.7
    return m2 - (v*t)**2/2, -v*v*t, -v*v, v*t, v, 0., -v*v/2, 0.


A, T0, Finf = 1.2, 1.5, 2.4


def slow(t):
    # Evaluation for finite tests. E_j(x) = integral_1^infty exp(-x r)/r^j dr.
    z = T0+t
    x = 1.+log(z/T0)
    amp = A*A
    e2 = float(expn(2, x))
    F = Finf - amp*(1.-exp(x)*e2)/x
    dF = amp*exp(1.)*e2/(T0*x)
    ddF = -amp*exp(1.)*(float(expn(1, x))/x + e2/x**2)/(T0*z)
    phi = A*log(x)
    dphi = A/(z*x)
    ddphi = -A*(x+1.)/(z*x)**2
    y = exp(phi/A)
    V = -amp*exp(-2.*(y-1.))/(2.*T0*T0*y*y)
    Vphi = -2.*(1.+y)*V/A
    return F, dF, ddF, phi, dphi, ddphi, V, Vphi


def background(model, end):
    residuals = []
    for t in np.linspace(0., end, 151):
        F, dF, ddF, phi, v, acc, V, Vphi = model(float(t))
        assert F > 0. and v > 0.
        residuals.extend([v*v/2+V, v*v/2-V+ddF, acc+Vphi])
    err = max(map(abs, residuals))
    assert err < 5e-13
    print(model.__name__, "max background equations residual", f"{err:.3e}")


def tensor_probe(model, end, k):
    # (h1,h1_dot,h2,h2_dot) are independent unit initial data.
    def flow(t, y):
        F, dF = model(t)[:2]
        damping = dF/F
        a, b, c, d = y
        return [b, -damping*b-k*k*a, d, -damping*d-k*k*c]

    samples = np.linspace(0., end, 257)
    dt = float(samples[1])
    sol = solve_ivp(flow, (0., end), [1., 0., 0., 1.], t_eval=samples,
                    rtol=2e-13, atol=3e-15, method="DOP853", max_step=dt)
    assert sol.success
    F, rate, ddF, phi, v, acc, V, Vphi = np.asarray([model(t) for t in samples]).T
    h, dh, j, dj = sol.y
    D = h*dj - j*dh
    ratio_err = np.max(np.abs(D-F[0]/F))
    assert ratio_err < 2e-10 and np.min(D)>0.
    # Recover v^2/F using only a numerical determinant history, without
    # invoking its exact formula. Five-point centred derivative stencils.
    z = np.log(D)
    start, prev, cur, nxt, endpts = z[:-4], z[1:-3], z[2:-2], z[3:-1], z[4:]
    d1 = (start - 8.*prev + 8.*nxt - endpts)/(12.*dt)
    d2 = (-start + 16.*prev - 30.*cur + 16.*nxt - endpts)/(12.*dt*dt)
    readout = d2-d1**2
    pred = (v*v/F)[2:-2]
    inv_err = np.max(np.abs(readout-pred))
    assert inv_err < 2.e-6, inv_err
    # A mathematical energy estimate for the linear wave mode, not a
    # physical energy balance of the spacetime.
    norm = (dh*dh+k*k*h*h)/2
    if model is slow:
        assert np.max(np.diff(norm)) < 2.e-12
        assert np.all(np.diff(D)<0.)
    print(model.__name__, "k", k, "D(final)", f"{D[-1]:.10f}",
          "max ratio error", f"{ratio_err:.3e}", "max inverse error", f"{inv_err:.3e}")


def other_models():
    # P = kappa/2 (X-X0)^2, homogeneous, P(X0)=P_X(X0)=0.
    v, kappa = 1.7, 0.35
    X0 = v*v/2
    def pressure(s):
        return 0.5*kappa*(s*s/2-X0)**2
    h = 1.e-4
    assert pressure(v)==0.
    assert abs((pressure(v+h)-pressure(v-h))/(2*h))<4.e-9
    kin=(pressure(v+h)-2*pressure(v)+pressure(v-h))/(h*h)
    assert abs(kin-kappa*v*v)<1.e-8
    # A two-derivative field at a double root has no quadratic spatial gradient.
    assert abs((kappa*0.5*(h*h/2)**2)/(h*h))<5.e-10
    print("P(X) at double root, time kinetic coefficient", f"{kin:.9f}")
    # Sech solution phi=t with general Z and V. Derivatives from its explicit form.
    beta, m2 = 0.52, 2.1
    for t in np.linspace(-5.,5.,81):
        y = tanh(beta*t)
        F = m2/cosh(beta*t)**2
        Fp = -2*beta*F*y
        Fpp = 2*beta*beta*F*(3*y*y-1)
        Z = 2*beta*beta*F*(1.-3*y*y)
        V = beta*beta*F*(3*y*y-1)
        W = Z + 1.5*Fp*Fp/F
        assert abs(Z/2+V)+abs(Z/2-V+Fpp)<1.e-13
        assert abs(W/F-2*beta**2)<1.e-13
    print("sech profile, invariant kinetic ratio W/F", f"{2*beta**2:.8f}")


def weighted_integrals():
    # Use x=1+ln(1+t/T0) to avoid evaluating exp at infinity.
    B = integral(lambda x:A*A*(1.-exp(1.-x))/x**2, 1., np.inf)
    assert abs(B-(Finf-slow(0.)[0]))<1.e-12
    assert abs(B-A*A*exp(1.)*float(expn(1,1.)))<1.e-12
    for t in [0.,.65,5.,12.,1.e6]:
        x0=1.+log(1.+t/T0)
        remainder=integral(lambda x:A*A*(1.-exp(x0-x))/x**2,x0,np.inf)
        assert abs(Finf-slow(t)[0]-remainder)<4.e-12
    print("slow profile, integral t*phi_dot^2 =",f"{B:.12f}")
    # Numerical Cauchy checks for unequal threshold increments of slow(t).
    s = 1.
    ts = np.geomspace(s,1.e10,1201)
    phi = np.asarray([slow(t)[3] for t in ts])
    for n in [12,24,60,120,240,600,1200]:
        d=phi[::1200//n]
        costs=np.diff(d)**2/np.diff(np.log(ts[::1200//n]))
        assert np.sum(costs)<B*(1.+1.e-12)
    print("Cauchy bound from 1200 intervals", f"{np.sum(costs):.12f}")
    for n in [100,1000,10000,100000]:
        j=np.arange(n+1,dtype=float)
        c2=np.sum(1/np.diff(j**2))
        c3=np.sum(1/np.diff(j**3))
        print(f"n={n}, unit-increment lower bound for t_n=t0 exp(n^2) {c2:.8f}, exp(n^3) {c3:.8f}")
    # A smooth positive piecewise construction in log time. Endpoints have
    # the same slope locally, and each interval gets the precise integral.
    # Only a finite sample for numerics; the infinite-series proof is analytic.
    def cutoff(z):
        if z <= 0.: return 0.
        if z >= 1.: return 1.
        w=1./z-1./(1.-z)
        return exp(-w)/(1.+exp(-w)) if w>0 else 1./(1.+exp(w))
    def test_bump(width):
        return lambda u:cutoff(2*u/width-1.)*cutoff(2*(1.-u)/width-1.)
    for width in [.16,.08,.04]:
        bump=test_bump(width)
        area=integral(bump,0.,1.)
        ratio=integral(lambda u:bump(u)**2,0.,1.)/area**2
        assert 1.<ratio<1./(1.-2*width)+1.e-10
        print("unit-area smooth bump, width",width,"squared norm", f"{ratio:.8f}")


if __name__ == "__main__":
    other_models()
    for mod in [parabola,slow]:
        background(mod,2.)
        for k in [.6,2.3,5.]:
            tensor_probe(mod,2.,k)
    weighted_integrals()
