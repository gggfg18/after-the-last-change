"""Finite checks of the ell=1 material example. Run python -B -W error.

c=8*pi*G=1, Lambda=3/2, end radius 1, signature (-+++).
U=(cos(phi),sin(phi)*x), x on the unit S^3, target S^4. The eigenvalue
of -Delta on x is 3. The coupling kappa=10^-24 is a test value; a finite
grid is not a uniform admissibility or nonlinear stability proof.

Decimal keeps b-1 (~10^-86 at L=14) visible. Derivatives of the reference
history and thermodynamic partials are cross-checked by centered differences.
The last test starts from *changed* Cauchy data and evolves the homogeneous
post-reaction Einstein and wave-map equations, not a fixed background.
"""
from decimal import Decimal as D, localcontext
from functools import lru_cache
from math import exp, expm1, log1p, sin, cos, sqrt, acosh
import numpy as np
from scipy.integrate import solve_ivp


LAMBDA = D("1.5")
KAPPA = D("1e-24")
EIG = D(3)
DL = D("1e-42")


def atan_reciprocal(n):
    x = 1/D(n)
    total = D(0)
    term = x
    j = 1
    while True:
        updated = total + term/j
        if updated == total:
            return updated
        j += 2
        total, term = updated, -term*x*x


def sincos(x):
    s, c = x, D(1)
    st, ct = x, D(1)
    i = 2
    while True:
        ct *= -x*x/(i*(i-1))
        st *= -x*x/(i*(i+1))
        if (s+st, c+ct) == (s, c):
            return s, c
        s, c = s+st, c+ct
        i += 2


def d1(f, x):
    return (f(x+DL)-f(x-DL))/(2*DL)


def d2(f, x):
    return ((f(x+DL)-f(x))+(f(x-DL)-f(x)))/(DL*DL)


def run_profiles():
    pi = 16*atan_reciprocal(5)-4*atan_reciprocal(239)
    one, two = D(1), D(2)
    p23, p43 = two/3, D(4)/3
    worst = {}

    def check(label, a, b, scale=1):
        err = abs(a-b)/D(scale)
        worst[label] = max(err, worst.get(label, D(0)))
        assert err < D("1e-50"), (label, err, a, b)

    @lru_cache(None)
    def profile(L):
        assert L > 10
        z = (-L).exp()
        t = (-L*L).exp()
        B = (-t).exp()
        w = (100-L*L).exp()
        phi = pi*(1-w)/2
        s, c = sincos(phi)
        if L < 11:
            a = 1/(11-L)
            tail = (1-a).exp()
            g, dg = 1-tail, tail*a*a
        else:
            g, dg = one, D(0)
        R = L*L*g
        RL = 2*L*g+L*L*dg
        H = 2*L*t*R
        Hp = 2*t*((1-2*L*L)*R+L*RL)*R
        Q = 2*(1-1/B**2)-4*H**2-2*Hp
        n = B**(-3)
        density = 3*(H**2+1/B**2)-LAMBDA
        pressure = density/3+Q
        entropy = ((density+3*Q/4)/(D("1.5")*n**p43)).ln()-z*z
        vel = pi*L*w*R
        acc = pi*w*((1-2*L*L)*R+L*RL)*R
        K = vel*vel/2
        F = (acc+3*H*vel+EIG*s*c/B**2)/s
        em = K+EIG*s*s/(2*B**2)
        pm = K-EIG*s*s/(6*B**2)
        return dict(L=L, z=z, B=B, H=H, Hp=Hp, R=R, Q=Q, n=n,
                    rho=density, p=pressure, sigma=entropy,
                    s=s, c=c, phi=phi, vel=vel, K=K, F=F, em=em, pm=pm)

    def correction(P, n, u0):
        return (P['F']*(u0-P['c']) - P['K']*(n/P['n'])**2
                - EIG*n**p23*P['s']**2/2)

    def rho(P, n, sigma, u0):
        return (D("1.5")*n**p43*(sigma+P['z']**2).exp()-3*P['Q']/4
                + KAPPA*correction(P, n, u0))

    def lc(P, n, sigma):
        return D("1.5")*n**p43*(sigma+P['z']**2).exp()-3*P['Q']/4

    def fluid(L):
        P = profile(L)
        return rho(P, P['n'], P['sigma'], P['c'])

    # Also sample both sides of the smooth join at 11.
    samples = [D(a) for a in ("10.00000001", "10.0001", "10.01",
                              "10.025", "10.05", "10.08", "10.1", "10.25",
                              "10.5", "10.9", "10.99", "11", "11.2",
                              "12", "13", "14")]
    min_heat = one
    min_w = D(99)
    min_cs = one
    max_cs = D(0)
    for L in samples:
        P = profile(L)
        n, sigma, z, s, c = (P[k] for k in ('n', 'sigma', 'z', 's', 'c'))
        B, H, R = (P[k] for k in ('B', 'H', 'R'))
        val = lambda k: lambda t: profile(t)[k]
        dot = lambda k: R*d1(val(k), L)
        ddot = lambda k: R*(R*d2(val(k), L)+d1(val('R'), L)*d1(val(k), L))
        check("geometry", dot('B')/B, H, abs(H))
        check("geometry", ddot('B')/B, H*H+P['Hp'], abs(H))
        check("geometry", dot('n'), -3*n*H, abs(H))
        check("geometry", 1/B**2-(P['rho']+P['p'])/2, P['Hp'], abs(H))
        check("phi", dot('phi'), P['vel'], abs(P['vel']))
        check("K", dot('phi')**2/2, P['K'], P['K'])
        # Extrinsic equations for the pole and the coefficient of x.
        # |dU|^2 = -phi'^2 + 3 sin(phi)^2/B^2.
        norm = -dot('phi')**2+EIG*s*s/B**2
        check("wave", -ddot('c')-3*H*dot('c')+norm*c, P['F']*s*s)
        check("wave", -ddot('s')-3*H*dot('s')-EIG*s/B**2+norm*s, -P['F']*s*c)
        check("F", (ddot('phi')+3*H*dot('phi')+EIG*s*c/B**2)/s, P['F'])
        # Paired stress and enthalpy tests before multiplying by kappa.
        Cn = lambda t: correction(P, t, c)
        check("stress", Cn(n), -P['em'])
        check("stress", n*d1(Cn, n)-Cn(n), -P['pm'])
        # Hold the actual U_0 fixed when taking a material derivative.
        check("fixed-U", d1(lambda t: correction(profile(t), n, c), L), D(0))
        check("energy", dot('em')+3*H*(P['em']+P['pm']), -P['F']*dot('c'))
        check("energy", (R*d1(fluid,L)+3*H*(P['rho']+P['p']
              -KAPPA*(P['em']+P['pm'])))/KAPPA, P['F']*dot('c'))
        r_n = lambda t: rho(P, t, sigma, c)
        rf = r_n(n)
        pf = n*d1(r_n, n)-rf
        check("density", rf+KAPPA*P['em'], P['rho'])
        check("pressure", pf+KAPPA*P['pm'], P['p'])
        cs = n*d2(r_n, n)/d1(r_n, n)
        assert rf > abs(pf) and 0 < cs < 1
        min_cs, max_cs = min(min_cs, cs), max(max_cs, cs)
        min_w = min(min_w, rf+pf)
        rt = d1(lambda t: rho(P,n,t,c), sigma)
        rz = -d1(lambda t: rho(profile(t),n,sigma,c),L)/z
        lc_z = -d1(lambda t: lc(profile(t),n,sigma),L)/z
        check("entropy", rz, lc_z)
        check("entropy", dot('sigma'), z*R*rz/rt)
        assert rt/n > 0 and dot('sigma') > 0
        min_heat = min(min_heat, dot('sigma'))
        # Extra finite controls, off the exact solution with its tiny kappa.
        for u0 in (D(-1), D(0), D(1)):
            for nt in (D(".95"), D("1.05")):
                rnd = lambda v: rho(P, v, sigma, u0)
                r1 = d1(rnd, nt)
                assert rnd(nt) > abs(nt*r1-rnd(nt)) and 0 < nt*d2(rnd,nt)/r1 < 1
                assert -d1(lambda t: rho(profile(t),nt,sigma,u0),L)/z > 0
    FF = profile(samples[0])['F']
    # At L -> 10+, phi''/sin(phi) -> 100^2.
    assert abs(FF-(D(10000)+EIG*(2*(-D(100)).exp()).exp())) < D(".02")
    assert abs(profile(samples[-1])['F']) < D("1e-32")
    print(f"texture: {len(samples)} active samples, {6*len(samples)} off-orbit states, "
          f"kappa={KAPPA:.0E}, ell=1, lambda=3")
    print("max scaled residuals", " ".join(f"{k}={float(v):.2g}" for k,v in sorted(worst.items())))
    print(f"min W={min_w:.5f}, sound^2 range=[{min_cs:.9f},{max_cs:.9f}], "
          f"min active entropy rate={min_heat:.4E}, F near 10={FF:.7f}")


def changed_data():
    # Evolution variables are (log(b)/kappa, h/kappa, eta, eta').
    # The factors of kappa prevent losing gravitational feedback to roundoff.
    k = float(KAPPA)
    threshold = .05
    for seed in [1e-2, 1e-4, 1e-6, 1e-8]:
        entropy = log1p(k*sin(seed)**2)

        def eq(s, state):
            U,H,e,v = state
            u = k*U
            return [H, -exp(-2*u)*expm1(entropy-2*u)/k
                    -.5*(v*v-exp(-2*u)*sin(e)**2), v,
                    3*exp(-2*u)*sin(e)*cos(e)-3*k*H*v]

        def stop(s, state):
            return state[2]-threshold

        stop.terminal = True
        stop.direction = 1
        sol = solve_ivp(eq, [0.,20.], [0.,0.,seed,0.], events=stop, method='DOP853',
                        rtol=2e-12, atol=1.e-22, max_step=.025)
        assert sol.success and sol.status == 1
        U,H,e,v = sol.y
        u = k*U
        G = (3*k*H**2 + 3*np.expm1(-2*u)/k - 1.5*np.expm1(entropy-4*u)/k
             + 1.5*np.exp(-2*u)*np.sin(e)**2 - .5*v**2)
        assert np.max(abs(G)) < 1.e-11
        assert np.min(v) >= 0 and np.min(np.diff(e)) >= 0
        linear = acosh(threshold/seed)/sqrt(3.)
        assert abs(sol.t[-1]-linear) < .005
        print(f"texture: perturbed data seed={seed:.0e} to eta=.05 at s={sol.t[-1]:.6f}, "
              f"linear comparison={linear:.6f}, max constraint/kappa={max(abs(G)):.2g}")


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 240
        run_profiles()
    changed_data()
