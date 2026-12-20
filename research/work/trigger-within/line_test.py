"""Check the positive line model, B1-B12. No files, external time schedule or RNG."""
import numpy as np
from numpy import pi
from scipy.integrate import quad, solve_ivp

Id = np.eye(2, dtype=complex)
X = np.array([[0, 1], [1, 0]], dtype=complex)
Y = np.array([[0, -1j], [1j, 0]], dtype=complex)
Z = np.diag([1, -1]).astype(complex)
Had = (X+Z)/np.sqrt(2)
m = 1.3


def bump(x):
    return np.exp(4.0-1/(x*(1-x))) if 0 < x < 1 else 0.0


def gamma(x, extra):
    return Id+bump(x)*((0.9+extra)*Id+0.2*np.cos(5*x)*X+0.3*np.sin(6*x)*Z+extra*0.4*Y)


def A(x):
    return bump(x)*(0.84*X*np.sin(7*x)+1.2*Y*np.cos(3*x)-0.37*Z)


def flow(E, extra=0., common=0.):
    k = np.sqrt(2*m*E)

    def rhs(x, flat):
        u = flat[:4].reshape(2, 2)
        g = gamma(x, extra)-Id+common*bump(x)*Id
        return np.r_[(1j*(k*g-A(x))@u).ravel(), (u.conj().T@g@u).ravel()]

    out = solve_ivp(rhs, (0., 1.), np.r_[Id.ravel(), np.zeros(4)],
                    method="DOP853", rtol=8e-13, atol=8e-14, dense_output=True)
    assert out.success
    data = out.y[:, -1].reshape(2, 2, 2)
    return data[0], (m/k)*data[1], out.sol


def root(g):
    w, v = np.linalg.eigh(g)
    assert w.min() > 0.
    return (v*np.sqrt(w))@v.conj().T


def derivative(f, x, h):
    return (f(x-2*h)-8*f(x-h)+8*f(x+h)-f(x+2*h))/(12*h)


def check_flux():
    # Noncommuting smooth matrices plus a common and a spin-dependent delay.
    integral = quad(bump, 0, 1, epsabs=1e-13, epsrel=1e-13)[0]
    for E in (.23, 1.605, 4.7):
        k = np.sqrt(2*m*E)
        S, Q, sol = flow(E)
        assert np.linalg.norm(S.conj().T@S-Id) < 2e-11
        h = E*.0004
        d = derivative(lambda e: flow(e)[0], E, h)
        assert np.linalg.norm(-1j*S.conj().T@d-Q) < 4e-9
        for x in np.linspace(.06, .94, 17):
            g = gamma(x, 0.)
            f = lambda u: np.exp(1j*k*u)*sol(u)[:4].reshape(2, 2)
            phi = root(g)@f(x)
            dphi = np.linalg.solve(root(g), -1j*derivative(f, x, 4e-5)+A(x)@f(x))
            assert np.linalg.norm(dphi-k*phi) < 2e-8
            j = phi.conj().T@np.linalg.solve(g, dphi)/m
            assert np.linalg.norm(j-(k/m)*Id) < 2e-8
        for c in (0.3, 2.8):
            S2, Q2, _ = flow(E, common=c)
            assert np.linalg.norm(S2-S*np.exp(1j*k*c*integral)) < 2e-10
            assert np.linalg.norm(Q2-Q-m*c*integral/k*Id) < 2e-10
        for extra in (.04, .31, 1.7):
            R, _, _ = flow(E, extra=extra)
            # For a two-dimensional unitary, the optimal distance over
            # states including ancillas is the half-chord of its eigenvalues.
            distance = np.sqrt(max(0., 1-abs(np.trace(S.conj().T@R)/2)**2))
            bound = np.sin(min(pi/2, k*.4*extra*integral))
            assert 0. < distance <= bound+1e-10
    print("B1-B4/B8-B10 51 stationary flux checks, 3 delay matrices, 6 common phases and 9 speed bounds")


def gate(psi, U, axis):
    return np.moveaxis(np.tensordot(U, psi, axes=(1, axis)), 0, axis)


def controlled(psi, U, control, axis):
    ix = [slice(None)]*psi.ndim
    ix[control] = 1
    psi[tuple(ix)] = gate(psi, U, axis)[tuple(ix)]
    return psi


def check_records():
    # Axes j,r,d,basis,Q,M1,M2,probe record,copy1,copy2,reference.
    lengths = [pi, 1.09*pi]
    target = np.array([[.8, .1j], [.3j, -.5]], complex)
    target /= np.linalg.norm(target)
    count = 0
    for k in (.07, 1., 3.6):
        for omega in (.5, 1.2):
            state = np.zeros((2,)*11, complex)
            state[0,0,0,0,:,0,0,0,0,0,:] = target
            for axis in range(4):
                state = gate(state, Had, axis)
            state = controlled(state, X, 4, 5)
            for j,L in enumerate(lengths):
                turn = np.cos(omega*L/2)*Id-1j*np.sin(omega*L/2)*X
                for r in (1,2):
                    for d in (0,1):
                        ix = (j,r-1,d)
                        phase = k*((r-1)*(L+.6)+r*d*L)
                        state[ix] = np.exp(1j*phase)*gate(state[ix], turn, 1)
                # Second gate is at the exit of the selected branch.
                state[j] = controlled(state[j], X, 3, 5)
            state = controlled(state, np.diag([1., -1j]), 3, 2)
            state = gate(state, Had, 2)
            for ctl, dst in [(2,7), (5,8), (6,9)]:
                state = controlled(state, X, ctl, dst)
            assert abs(np.linalg.norm(state)-1.) < 2e-13
            for j,L in enumerate(lengths):
                flip = np.sin(omega*L/2)**2
                for r in (1,2):
                    for basis in (0,1):
                        mean = [np.cos(k*r*L), np.sin(k*r*L)][basis]
                        for a,b,h in np.ndindex(2,2,2):
                            prob = np.linalg.norm(state[j,r-1,:,basis,:,a,b,h,a,b,:])**2
                            expected = np.linalg.norm(target[a])**2*(flip if a!=b else 1-flip)
                            expected *= (1+(-1)**h*mean)/16
                            assert abs(prob-expected) < 5e-14
                            count += 1
    print("B5-B7",count,"joint record tests with an entangled reference and two copies")


def check_dwell():
    # Fourier synthesis in energy, for the first dwell moment and for
    # a pair of branches differing only by an extra common phase.
    n = 1024
    energies = .25+np.arange(n)*2./n
    dE = energies[1]-energies[0]
    k = np.sqrt(2*m*energies)
    a = np.sin(pi*np.arange(n)/n)**4
    a /= np.sqrt(np.sum(a*a*m/k*dE))
    ell = 1.9
    assert abs(np.sum(a*a*(m/k)*np.exp(1j*k*ell)*dE)) < .999
    for R in (1., 2.):
        dwell = 0.
        for x in (np.arange(40)+.5)*ell/40:
            spectrum = a*(m/k)*np.sqrt(R)*np.exp(1j*k*R*x)
            psi = dE*np.fft.fft(spectrum)/np.sqrt(2*pi)
            dwell += np.sum(abs(psi)**2)*2*pi/(n*dE)*ell/40
        assert abs(dwell-np.sum(a*a*(m/k)**2*dE)*R*ell) < 1e-11
    for w in np.linspace(1e-5, pi, 71):
        overlap = abs((1+np.exp(1j*w))/2)
        assert abs((1-overlap**2)-np.sin(w/2)**2) < 2e-15
    k = 10.**np.arange(0,-9,-1)
    E = k*k/(2*m)
    delta = m/k
    assert np.all(np.diff(delta)>0) and np.all(np.diff(np.sin(E*delta))<0)
    assert np.max(abs(np.arcsin(np.sin(E*delta))-E*delta)) < 2e-15
    E = 1.4
    S, Q, _ = flow(E)
    for a in (.25, .5, 2., 3.):
        # f(u)=E*(u/E)^a. Scattering at new energy z probes old f^{-1}(z).
        d = derivative(lambda z: flow(E*(z/E)**(1/a))[0], E, 2e-4)
        assert np.linalg.norm(-1j*S.conj().T@d-Q/a) < 1e-8
    print("B8-B12 wavepacket quadrature, 71 saturations, 9 low energies, 4 recalibrations")


if __name__ == "__main__":
    check_flux()
    check_records()
    check_dwell()
