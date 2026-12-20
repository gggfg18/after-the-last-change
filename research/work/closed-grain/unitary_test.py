"""Finite checks for CF15-40. No matrix here verifies a continuum field axiom."""
from math import atan, cos, exp, log, pi, sin, sqrt

import numpy as np
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.special import expit, logit


def close(x, y):
    assert_allclose(x, y, rtol=3e-10, atol=2e-11)


def adj(x):
    return x.conj().T


def proj(x):
    return np.outer(x, x.conj())


def mean(rho, op):
    return float(np.trace(rho @ op).real)


def trace_distance(x, y):
    return np.abs(np.linalg.eigvalsh(x-y)).sum()/2


def phase():
    # CF15 radial integral on S^3, integrating the start date analytically.
    k, alpha, delta = 1.3, .7, 2.4

    def surviving(t):
        h = quad(lambda u: 2*sin(pi*u)**2*np.logaddexp(0, k*(t-delta*u)),
                 0, 1, epsabs=1e-13)[0]
        return exp(-alpha*h/k)

    for t in (-8., -.5, 0., 2., 20., 28.):
        lo = (1+exp(k*t))**(-alpha/k)
        hi = (1+exp(k*(t-delta)))**(-alpha/k)
        assert lo < surviving(t) < hi
    close(log(surviving(20)/surviving(28))/8, alpha)
    # CF18 Cauchy date as Fourier transform of a positive-frequency state.
    for width in (.65, 1.2, 3.):
        power = lambda w: 2*width*exp(-2*width*w)
        close(quad(power, 0, np.inf)[0], 1.)
        close(quad(lambda w:w*power(w), 0, np.inf)[0], .5/width)
        for x in (-1.5, .3, 2.):
            amp = sum(c*quad(lambda w:sqrt(power(w))*f(w*x), 0, np.inf,
                             epsabs=1e-12, epsrel=1e-12)[0]
                      for c,f in [(1, cos), (-1j, sin)])
            close(abs(amp)**2/(2*pi), width/(pi*(x*x+width*width)))
    # CF19-21: condition on c via a first binary window, not a new draw.
    low, high, cap = .1, .35, .8
    cutoff = (logit(cap)-logit(low))/k
    def joint(t):
        l = max(-logit(high)/k, t-logit(cap)/k)
        r = -logit(low)/k
        return 0. if l>=r else quad(lambda c:surviving(t-c)/(pi*(1+c*c)), l, r)[0]
    assert joint(.4*cutoff)>joint(.97*cutoff)>0 and joint(1.01*cutoff)==0
    close(expit(logit(low)+k*cutoff), cap)
    print("CF15-22: radial bounds, Cauchy Fourier law, joint cutoff=%.7f"%cutoff)


def instrument():
    k,n,l,u,v = np.eye(5)
    I = np.eye(5)
    P = proj(k)+proj(l)+proj(v)
    sample_count = 0
    for a,b,d in [(0.,1.,.6),(.2,.8,1.1),(.35,.46,2.7),(.02,.97,1.9)]:
        H = (pi/d)*proj((u-v)/sqrt(2.))
        U = expm(-1j*d*H)
        rho = a*proj(k)+(1-b)*proj(n)+(b-a)*proj(u)
        rho_d = U@rho@adj(U)
        close(mean(rho,P),a)
        close(mean(rho_d,P),b)
        E = mean(rho_d,H)
        Q = U@P@adj(U)
        for theta in (0., .37, 1.11, pi/2):
            # Rotate the two success outputs, including CF25 as the last case.
            V = expm(theta*(np.outer(l,v)-np.outer(v,l)))
            yes, no = V@P, I-P
            close(adj(yes)@yes+adj(no)@no,I)
            sigma = yes@rho_d@adj(yes)/b
            tau = b*sigma+no@rho_d@adj(no)
            delta = trace_distance(tau,rho_d)
            close(delta,(b-a)*sin(theta))
            gain = (b-a)*cos(theta)**2/b
            for t in (0.,d/7,d,1.8*d,8.42*d):
                T = expm(-1j*t*H)
                close(mean(T@sigma@adj(T),I-P),gain*sin(pi*t/(2*d))**2)
            if theta == pi/2:
                close(delta,b-a)
                close(mean(sigma,Q),1.)
                continue
            for frac in (.02,.25,.6):
                # Choose y strictly inside the positive-L_y range.
                root = (b-a-delta)/(sqrt(a+3*(b-a-delta))+sqrt(a))
                y = frac*root**2/E
                L = 1-(delta+2*y*E+(sqrt(a)+sqrt(y*E))**2)/b
                D = expm(-y*H)
                B = D@(I-Q)@D
                exact = mean(sigma,B)
                assert 0 < L <= exact+1e-13
                close(exact,gain*((1+exp(-pi*y/d))/2)**2)
                # Fold the full Cauchy measure onto a period and integrate
                # the logarithmic zero at 0, independently of complex time.
                s = pi*y/d
                def folded(t):
                    return np.sinh(s)/(4*d*(np.sinh(s/2)**2+cos(pi*t/(2*d))**2))
                cost = 2*quad(lambda t: -log(gain*sin(pi*t/(2*d))**2)*folded(t),
                              0,d,epsabs=1e-10,epsrel=1e-10,limit=200)[0]
                close(cost,-log(exact))
                assert cost <= -log(L)+1e-10
                w = (atan(2*d/y)-atan(d/y))/pi
                avg = quad(lambda t:gain*sin(pi*t/(2*d))**2*y/(pi*((t+d)**2+y*y)),
                           0,d,epsabs=1e-14)[0]/w
                assert w*log(avg) >= log(L)-1e-12
                sample_count += 1
    print("CF23-27: four exact disturbance saturations, %d Poisson integrals and interval bounds"%sample_count)


def parity():
    # CF29-30: selected Fock matrix elements and both Einstein equations.
    for N in (1,2,5):
        G = .75
        a = sqrt(8*G*(N+1/240)/(3*pi))
        rho = (N+1/240)/(2*pi*pi*a**4)
        lam = 1.5/a**2
        close(3/a**2-lam,8*pi*G*rho)
        close(-1/a**2+lam,8*pi*G*rho/3)
        I = np.eye(N+2)
        x = np.diag(np.sqrt(np.arange(1,N+2)),1)
        phi = (x+x.T)/sqrt(4*pi*pi*a*a)
        A, B = np.kron(I[N],I[0]), np.kron(I[N-1],I[1])
        for sign in (-1,1):
            z = (A+sign*B)/sqrt(2.)
            close(z@np.kron(phi,phi)@z, sign*sqrt(N)/(4*pi*pi*a*a))
    # Pair of local matrix algebras illustrating CF31-36, not a field.
    z = np.diag([1.,-1.])
    x = np.array([[0.,1.],[1.,0.]])
    J = np.eye(2)
    I = np.eye(4)
    A, B = np.kron(x,J), np.kron(J,x)
    U = np.kron(z,z)
    plus,minus = (I+U)/2,(I-U)/2
    rng = np.random.default_rng(805)
    M = rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    flip = np.kron(U,U)
    project = np.kron(plus,plus)+np.kron(minus,minus)
    omega = np.array([1,0,0,2])/sqrt(5)
    for g in (.003,.4,1.,8.):
        first = expm(g*(project-np.eye(16)))
        second = expm(.5*g*(flip-np.eye(16)))
        close(first,second)
        def evolve(T):
            return (first@T.ravel()).reshape(4,4)
        close(evolve(M),.5*((1+exp(-g))*M+(1-exp(-g))*U@M@U))
        close(evolve(A@B)-evolve(A)@evolve(B),(1-exp(-2*g))*A@B)
        close(evolve(proj(omega)),proj(omega))
        close(evolve(A@A)-evolve(A)@evolve(A),(1-exp(-2*g))*I)
        # No shared noise: a product map restores mixed multiplicativity.
        product = np.kron(z,J)
        independent = expm(.5*g*(np.kron(product,product)-np.eye(16)))
        other = np.kron(J,z)
        independent = independent@expm(.5*g*(np.kron(other,other)-np.eye(16)))
        close((independent@(A@B).ravel()).reshape(4,4),evolve(A)@evolve(B))
        assert np.linalg.norm(independent@proj(omega).ravel()-proj(omega).ravel())>1e-5
    print("CF29-36: field coefficients, Einstein components, identical averages, common-noise defect and independent control checked.")


if __name__=="__main__":
    phase()
    instrument()
    parity()
