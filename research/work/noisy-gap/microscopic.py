"""Finite diagnostics for C1-C13. The asymptotic statements use the proofs."""
import math
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm
from scipy.special import rel_entr

rng = np.random.default_rng(30467)


def oscillators():
    n, w, coupling = 45, 1.7, 0.73 + 0.19j
    a = np.diag(np.sqrt(np.arange(1., n)), 1)
    h0 = w * np.diag(np.arange(n))
    v = (coupling * a.T + coupling.conjugate() * a) / 2
    parity = (-1.) ** np.arange(n)
    for t in (.01, .5, 1.3, math.pi, 3.8):
        up, um = (expm(-1j*t*(h0 + sign*v)) for sign in [1, -1])
        for temp in (0., .6, 1.):
            p = np.arange(n) == 0 if not temp else np.exp(-np.arange(n)*w/temp)
            p = p / p.sum()
            factor = 1 if not temp else 1/np.tanh(.5*w/temp)
            gamma = abs(coupling)**2 * (1-np.cos(w*t))*factor/w**2
            observed = ((um.conj()*up).sum(axis=0)*p).sum()
            assert abs(observed-np.exp(-gamma)) < 1e-11
        assert abs(np.vdot(um[:, 0], parity*up[:, 0]) - 1) < 1e-11
        branch = np.vdot(um[:, 0], np.eye(n)[0])
        assert abs(abs(branch)-np.exp(-gamma/factor/4)) < 1e-11
    print('C1,C8 15 dephasing amplitudes and 5 joint parity tests passed')


def spin():
    def F(r):
        return ((1+r)*np.log1p(r)+(1-r)*np.log1p(-r))/2
    for _ in range(100):
        xy = rng.normal(size=(9, 2))
        xy *= rng.uniform(.02, .94)/np.linalg.norm(xy, axis=1).max()
        r = np.linalg.norm(xy, axis=1).max()
        distances = np.linalg.norm(xy[:, None] - xy[None, :], axis=-1)
        i, j = np.unravel_index(distances.argmax(), distances.shape)
        d = distances[i, j]
        prior = rng.dirichlet(np.ones(9))
        axis = np.array([np.cos(.13), np.sin(.13)])
        p = (1+xy@axis)/2
        info = prior@(rel_entr(p, prior@p)+rel_entr(1-p, prior@(1-p)))
        assert 0 <= info <= min(F(r), d*d/(8*(1-r))) + 1e-12
        p = (1+xy[[i, j]]@((xy[i]-xy[j])/d))/2
        info = (rel_entr(p, p.mean())+rel_entr(1-p, 1-p.mean())).mean()
        assert info+1e-13 >= d*d/(8*(1+r))
        assert abs((1+abs(p[0]-p[1]))/2-(.5+d/4)) < 1e-13
    print('C2 100 finite tables, diameter tests and capacity bounds passed')


def infrared():
    for t in (1., 3.5, 15.):
        y = quad(lambda x: 2*math.sin(t*x/2)**2 * math.exp(-x)/x,
                 0, 35, epsabs=1e-11, epsrel=1e-12, limit=500)[0]
        assert abs(y-.5*math.log1p(t*t)) < 1e-10

    # J(w) = w^1.5 exp(-w). G(t) and Gamma_0 by Gamma integrals.
    for t in (1., 11., 130.):
        g0 = math.sqrt(math.pi)*(1-((1-1j*t)**(-.5)).real)
        gt = 2*math.sqrt(math.pi)*(((1-1j*t)**.5).real-1)
        check = quad(lambda x: 4*math.sin(.5*t*x*x)**2*math.exp(-x*x)/x**2,
                     0., 6., limit=3000)[0]
        assert abs(check-gt) < 1e-7
        for temp in (.05, .2, .7):
            def fun(x):
                return 4*math.sin(.5*t*x*x)**2*math.exp(-x*x)/math.tanh(x*x/(2*temp))
            exact = quad(fun, 0, 6, limit=3000)[0]
            # uniform estimate from 1/x - n(x) <= min(1,1/x)
            assert -1e-8 <= g0 + 2*temp*gt-exact <= 16*math.sqrt(temp)

    for j in (6, 10, 20, 70, 150, 250):
        t = 1.5*2**j
        idx = np.arange(1., j+70.)
        gamma = np.dot(idx, (1-np.cos(t*2.**(-idx))))
        assert gamma >= j*(1-math.cos(1.))
        # At 2*pi*j! the first j phases are exactly integer turns.
        z = 2*math.pi
        y = 0.
        for k in range(j+1, j+25):
            z /= k
            y += 2*math.sin(z/2)**2
        assert y <= 2*math.pi**2/((j+1)**2-1)
    prob = .5+.25*(1/math.hypot(100, 1)+1/math.hypot(100+math.pi, 1))
    print('C3-C7 zero/positive T, cutoff examples, spin-only success %.9f'%prob)


def visible():
    # Uniform mu=3 on [1,2]. Exact time translations by 2*pi are orthogonal.
    t = 2*np.pi*np.arange(12.)
    d = t[:, None]-t[None, :]
    g = np.exp(1.5j*d)*np.sinc(d/(2*math.pi))
    np.testing.assert_allclose(g, np.eye(t.size), atol=2e-14)
    vacuum = math.exp(-3.)
    q10 = 1+(.1/vacuum-1)/3
    assert 1 < q10 < 2 and abs(vacuum*(1+3*(q10-1))-.1)<1e-15
    print('C9,C12 uniform band, E*=4.5, large table success %.8f, 10th quantile %.8f'
          %(1-vacuum, q10))
    # finite-outcome independent slots. I converges to D(P||Q)
    from scipy.stats import binom
    noise, signal = .07, .78
    q = np.array([noise, 1-noise])
    p = np.array([signal, 1-signal])
    kl = rel_entr(p, q).sum()
    chi = ((p-q)**2/q).sum()
    for m in (1, 12, 300, 4000):
        k = np.arange(m+1)
        L = ((k*p[0]/q[0])+(m-k)*p[1]/q[1])/m
        mix = binom.pmf(k, m, noise)@(L*np.log(L))
        assert -1e-10 <= mix <= chi/m+1e-12
        assert kl-mix > -1e-10
    # lower sum C11 tends to integral in nested low T/fine mesh tests
    for cells in (1, 4, 16, 100):
        low = 1+np.arange(cells)/cells
        b = 3./cells
        temp = 1.e-5
        lower = (low*b-temp*((1+b)*np.log1p(b)-b*np.log(b))).sum()
        assert 4.5-1.5/cells-0.001 < lower < 4.5
    print('C10,C11 finite slot test, KL %.8f, mesh lower %.8f'%(kl, lower))


def energy_change():
    n, w, temp, alpha = 58, 1.1, .85, 1.1-.31j
    a = np.diag(np.sqrt(np.arange(1., n)), 1)
    disp = expm(alpha*a.T-alpha.conjugate()*a)
    E = np.arange(n)*w
    pk = np.exp(-E/temp)
    pk /= pk.sum()
    bath = 1/np.expm1(w/temp)
    joint = abs(disp)**2 * pk[None, :]
    diff = E[:, None]-E[None, :]
    for s in (0., .5, .99, 2., 4., 5.5):
        val = np.sum(joint*np.exp(1j*diff*s))
        z = np.exp(1j*w*s)
        exact = np.exp(abs(alpha)**2*((1+bath)*(z-1)+bath*(z.conjugate()-1)))
        assert abs(val-exact)<2e-12
    assert abs(np.sum(joint*diff)-w*abs(alpha)**2)<1e-11
    assert abs(np.sum(joint*diff**2)-(w*abs(alpha)**2)**2
               - w*w*abs(alpha)**2*(1+2*bath))<1e-10
    # C13 check one event on spin plus displaced bath without dropping spin coherence.
    psi = np.vstack((disp, 1j*disp.conj().T))/np.sqrt(2)
    for _ in range(15):
        vec = rng.normal(size=(2*n, 4))+1j*rng.normal(size=(2*n, 4))
        q, _ = np.linalg.qr(vec)
        val = np.sum(np.abs(q.conjugate().T@psi)**2*pk)
        ref = np.sum(abs(q)**2*np.tile(pk, 2)[:, None])
        for threshold in (-1., .5, 2., 3.7):
            bound = np.sqrt(val*joint[diff>threshold].sum())+np.sqrt(ref*np.exp(threshold/temp))
            assert val <= bound + 1e-10
    print('C13 six characteristic functions, first two moments and 60 effect bounds passed')


def deadlines():
    # C14: exact enumeration by number of occupied false slots.
    from scipy.stats import binom
    p, q = np.array([.82, .18]), np.array([.08, .92])
    ratio = (p/q)[:, None]
    for m in (1, 2, 5, 48, 320):
        k = np.arange(m)
        false = k*ratio[0]+(m-1-k)*ratio[1]
        weights = binom.pmf(k, m-1, q[0])
        info = np.log(m*ratio/(ratio+false))
        slack = np.log1p(false/m)
        assert np.min(info-np.minimum(math.log(m), np.log(ratio))+slack)>-1e-12
        assert slack@weights <= math.log(2)+1e-12
        assert -1e-12 <= p@info@weights <= min(math.log(m), rel_entr(p, q).sum())+1e-12
    # C15: compress a band to six wavepackets, including the thermal covariance.
    from scipy.special import roots_legendre
    x, w = roots_legendre(480)
    omega, weight = (x+3)/2, 1.5*w
    chi = np.cos(np.pi*x/2)**4
    norm = np.sqrt(weight@(chi**2))
    n = 1/np.expm1(omega/.3)
    target = (weight@chi)/norm
    thermal = weight@(chi**2*n)/norm**2
    errors = []
    for d in (8., 18., 36., 72.):
        signal = np.exp(-1j*np.outer(omega, np.arange(6)*d))*np.sqrt(weight[:, None])
        packets = signal*chi[:, None]/norm
        eigen, vectors = np.linalg.eigh(packets.conj().T@packets)
        modes = packets@(vectors/np.sqrt(eigen))@vectors.conj().T
        np.testing.assert_allclose(modes.conj().T@modes, np.eye(6), atol=1e-12)
        noise_error = np.linalg.norm(modes.conj().T@(n[:, None]*modes)/thermal-np.eye(6))
        bias_error = np.linalg.norm(modes.conj().T@signal-target*np.eye(6))/np.sqrt(thermal)
        errors.append(noise_error+bias_error)
    assert np.all(np.diff(errors)<0) and errors[-1] < .01
    print('C14,C15 five likelihood tests, six-mode scaled error %.8f'%errors[-1])


if __name__ == '__main__':
    oscillators()
    spin()
    infrared()
    visible()
    energy_change()
    deadlines()
