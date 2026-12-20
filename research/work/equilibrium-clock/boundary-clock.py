"""Numerical cross-checks for G1--G9, not data from experiments.

The second part computes an extra continuum benchmark for this particular
packet; it does not infer a theorem from a spatial or frequency cutoff.
Take c(k)=(1+tanh(k/2))/2, with the e^{-ikx} Fourier convention. The
inverse kernel for its derivative is r/(2 sinh(pi*r)), by integrating
sech^2(k/2)/4 (or substituting exp(k) in the beta integral). Thus its
kernel is delta/2+i PV[1/(2 sinh(pi*r))]; symmetry fixes the delta term.
On x>0 change variables y=expm1(2*pi*x)/(2*pi) and include the square roots
of both Jacobians. The odd part becomes i/(2*pi*(y-y')). Then u=ln(y)
gives i/(4*pi*sinh((u-u')/2)). Both changes preserve the principal value
on compact smooth tests. The multiplier is (1+tanh(pi*xi))/2.
Consequently D and D^2 of G8 have convolution kernels
  1/(4*pi*cosh(u/2)),  u/(8*pi^2*sinh(u/2)).
The functions are bounded as multipliers, so the kernel formulas also
hold for the compact Sobolev packets below. The thermal log coordinate
u=ln(expm1(2*pi*x)/(2*pi)) differs from ln(x) by O(exp(-n)) on the
packet, including the relative Jacobian error. In the limit, dilation
of the fixed sine on [0,1] gives n^2 r_n^2 -> pi^4/4 and
n^2 epsilon_n -> pi^4/2 by Plancherel and dominated convergence with
the squared frequency weight. The finite computations check both kernels,
a frequency-space evaluation, and a separate matrix compression.
"""
import numpy as np
from scipy.integrate import quad
from scipy.special import expit, roots_legendre
from math import pi, exp, expm1, log, sqrt, sinh, cosh, sin, cos, tanh


def quadrature(f, a, b):
    v, err = quad(f, a, b, epsabs=2.e-12, epsrel=2.e-12, limit=500)
    assert err < 1.e-9
    return v


def fourier_kernels():
    # Independent real sine/cosine transforms. Cutoffs here are only for
    # exponentially decaying integrals, not for the packet tails.
    for k in (0.01, .13, .4, 1., 2.):
        odd = quadrature(lambda r: sin(k*r)/sinh(r/2), 0., 88.)/(2*pi)
        d = quadrature(lambda r: cos(k*r)/cosh(r/2), 0., 88.)/(2*pi)
        dsq = quadrature(lambda r: r*cos(k*r)/sinh(r/2), 0., 88.)/(4*pi*pi)
        assert abs(odd+.5-expit(2*pi*k)) < 1.e-10
        assert abs(d-.5/cosh(pi*k)) < 1.e-10
        assert abs(dsq-d*d) < 1.e-10
        dck = quadrature(lambda w: cos(w*k)/cosh(w/2)**2, 0., 66.)/(4*pi)
        assert abs(dck-k/(2*sinh(pi*k))) < 1.e-10
    print("G6-G8: five Fourier probes for derivative, compressed Hilbert kernel, D and D^2 OK")


def packet(n):
    # w = ln(x) + 2n. Scale out exp(4n) before squaring derivatives.
    a = pi/n
    mass = quadrature(lambda w: 2/n*sin(a*w)**2, 0, n)
    deriv = quadrature(lambda w: 2/n*exp(-2*w)*(a*cos(a*w)-.5*sin(a*w))**2, 0., n)
    formula = -expm1(-2*n)*a*a*(a*a+1.25)/(2*n*(1+a*a))
    assert abs(mass-1) < 1.e-11
    assert abs(deriv/formula-1) < 2.e-9
    assert sqrt(deriv) < .5+a
    return 2*n+.5*log(deriv)


def log_nodes(n, N):
    z, weights = roots_legendre(N)
    v = .5*n*(z-3.)
    weights = .5*n*weights
    g = np.sqrt(2/n)*np.cos(.5*pi*z)
    assert abs(weights @ (g*g)-1) < 5.e-12
    return v, weights*g


def thermal_map(v, weights, shift):
    # Integrate shifted packet in the original logarithmic variable v.
    # x = shift+exp(v), u'=du/dv=2*pi*exp(v)/(1-exp(-2*pi*x)).
    z = 2*pi*(shift+np.exp(v))
    u = np.log(np.expm1(z)/(2*pi))
    jac = 2*pi*np.exp(v)/(-np.expm1(-z))
    return u, weights*np.sqrt(jac)


def continuum(n, N, shift=.5, cold_step=False):
    v, w = log_nodes(n, N)
    u, b = (v, w) if cold_step else thermal_map(v, w, 0.)
    delta = u[:, None]-u[None, :]
    kernel2 = np.divide(delta, np.sinh(delta/2), out=np.full_like(delta, 2.),
                        where=(delta != 0))/(8*pi*pi)
    r2 = .25 - b @ (kernel2 @ b)
    overlap = b @ ((1/(4*pi*np.cosh(delta/2))) @ b)
    us, bs = thermal_map(v, w, shift)
    later = b @ ((1/(4*pi*np.cosh((u[:, None]-us[None, :])/2))) @ bs)
    # The "cold_step" option is used only to test the unshifted kernels.
    epsilon = .5-2*overlap**2
    q = .5+2*later**2
    assert 0 < r2 < .25 and 0 < epsilon <= 4*r2+1.e-12
    if not cold_step and shift >= exp(-n):
        assert abs(q-.5) <= 2*r2+1.e-12
    return np.array([r2, epsilon, q])


def step_spectrum(n):
    # Parseval check of the step-kernel computation, integrating only the
    # exponentially decaying D multipliers. Use a stable transform near
    # the two removable singularities of the sine packet.
    def spectral_density(k):
        z = k*n/(2*pi)
        return n/(4*pi)*(np.sinc(z-.5)+np.sinc(z+.5))**2
    overlap = quadrature(lambda k: spectral_density(k)/cosh(pi*k), 0., 15.)
    moment = quadrature(lambda k: .5*spectral_density(k)/cosh(pi*k)**2, 0., 15.)
    return np.array([.25-moment, .5-2*overlap**2])


def log_packet_tests():
    for n in (2, 4, 8, 16, 32, 64, 128, 224):
        ln_deriv = packet(n)
        first = continuum(n, 32+3*n)
        second = continuum(n, 64+4*n)
        assert np.max(abs(first-second)) < 4.e-11
        r2, err, q = second
        assert (n*n*r2) < pi**4/4 + 1.e-6
        assert q < 1.+1.e-10
        if n <= 32:
            step = continuum(n, 64+4*n, cold_step=True)
            assert np.max(abs(step[:2]-step_spectrum(n))) < 2.e-10
            assert abs(sqrt(r2)-sqrt(step[0])) <= sqrt(exp(-n)*(2*log(2)-1)/(2*pi))
        if n >= 8:
            assert err < prev and ln_deriv > prev_ln
        prev, prev_ln = err, ln_deriv
        print(f"n={n:3d}  n^2*r_n^2={n*n*r2:11.7f}  n^2*error={n*n*err:11.7f}  "
              f"p-q(0.5)={1-err-q: .7f}  log ||f'||={ln_deriv:10.6f}")
    assert .93 < n*n*r2/(pi**4/4) < 1.01
    assert .93 < n*n*err/(pi**4/2) < 1.01


def folded_bounds():
    # The dyadic estimate only needs upper bounds for J(a). Use a finite
    # measure with atoms at the interval boundaries and add two long tails.
    indices = np.arange(-10., 16.)
    x = np.r_[0., 2.**indices, 2.**(indices+.41)]
    for slope in (-2., -.9, -.01, 0., .4):
        nu = (1.+x)**slope
        nu /= sum(nu)
        cn = tanh(.5)
        for W in (1., 1.01, 3., 7.99, 8., 18., 128., 1024.):
            rates = 2.**np.arange(1+int(np.floor(np.log2(W))))
            u = x[:, None]/rates[None, :]
            kernels = u/(1+u*u)*np.tanh(x[:, None]/2)
            eta = np.max(nu @ kernels)
            for s in (0., .01, .9, 2.14, 9.):
                loss = nu @ (1.-np.cos(s*x))
                assert loss <= eta/cn*(s*s+5*len(rates))+2*sum(nu[x>W])+1.e-12
    print("G4: 200 dyadic estimates on folded spectra OK")


def compressed_covariance(n, length, N, jump):
    # A distinct finite antiperiodic Fourier model. Its periodic evolution
    # does NOT leave the half interval invariant for all s. We compare only
    # the two displayed one-particle modes, which fit inside this interval.
    dx = length/N
    x = dx*(np.arange(N)+.5)-length/2
    k = (np.arange(N)+.5-N/2)*2*pi/length
    c = expit(k)
    start = x > 0
    f = np.zeros(N)
    ok = (x > exp(-2*n)) & (x < exp(-n))
    f[ok] = np.sqrt(2*dx/(n*x[ok]))*np.sin(pi/n*(np.log(x[ok])+2*n))
    f /= np.linalg.norm(f)
    f_s = np.roll(f, jump)
    assert np.all(f_s[~start] == 0) and abs(f @ f_s) < 1.e-15
    fourier = np.exp(-1j*np.outer(k, x))/sqrt(N)
    limited = fourier[:, start]
    cp = limited.conj().T @ (c[:, None]*limited)
    assert np.max(abs(cp+cp.conj()-np.eye(N//2))) < 5.e-12
    eig, vectors = np.linalg.eigh(cp)
    assert eig.min() > -1.e-12 and eig.max() < 1+1.e-12
    d = (vectors*np.sqrt(np.maximum(0., eig*(1.-eig)))) @ vectors.conj().T
    joint = np.block([[cp, d], [d, np.eye(N//2)-cp]])
    assert np.max(abs(joint @ joint - joint)) < 5.e-12
    a, b = f[start], f_s[start]
    r2 = np.linalg.norm(cp@a-.5*a)**2
    assert abs(r2 - (.25-np.linalg.norm(d@a)**2)) < 5.e-12
    probs = []
    for v in (a, b):
        modes = np.array([np.r_[v, np.zeros_like(a)], np.r_[np.zeros_like(a), a]]).T
        compressed = modes.conj().T @ joint @ modes
        assert np.max(abs(np.diag(compressed) - .5)) < 5.e-12
        both = np.linalg.det(compressed).real
        none = np.linalg.det(np.eye(2)-compressed).real
        assert min(both, none) >= -1.e-12
        right = 1-both-none
        assert abs(right - (.5+2*abs(a @ d @ v)**2)) < 5.e-12
        probs.append(right)
    p, q = probs
    assert 1-p <= 4*r2+1.e-12 and q-.5 <= 2*r2+1.e-12
    # F=1/2+2 z^2 from the Wick expansion, z(s)=sum |fhat(k)|^2 c(k) exp(isk).
    # Its spectral measure is positive and has the KMS reflection symmetry.
    powers = abs(fourier @ f)**2
    occ = powers*c
    dist = 2*np.convolve(occ, occ)
    dist[N-1] += .5
    freq = np.arange(1-N, N)*2*pi/length
    assert abs(dist.sum()-1) < 1.e-11
    assert np.max(abs(dist[:N][::-1] - np.exp(-freq[N-1:])*dist[N-1:])) < 1.e-11
    B2 = dist @ (freq*freq)
    deriv2 = powers @ (k*k)
    assert abs(B2-(deriv2 + 4*(occ @ k)**2)) < 1.e-9*deriv2
    assert deriv2*.99999 <= B2 <= deriv2*2.00001
    for rate in (.1, 1., 4., 20.):
        j1 = dist @ (freq*rate/(rate**2+freq**2))
        nu = dist[N-1:]+dist[:N][::-1]
        xplus = freq[N-1:]
        j2 = nu @ (xplus*rate/(rate**2+xplus**2)*np.tanh(xplus/2))
        assert abs(j1-j2) < 1.e-11
    s = dx*jump
    Fs = dist @ np.exp(1j*s*freq)
    assert abs(Fs-(.5+2*(b @ cp @ a)**2)) < 2.e-11
    assert abs(Fs-q) <= sqrt(2*(1-p))+1.e-11
    return np.array([r2, 1-p, q])


if __name__ == "__main__":
    fourier_kernels()
    folded_bounds()
    log_packet_tests()
    for n in (1.05, 1.4):
        ref = continuum(n, 128)
        errors = []
        for N in (256, 512, 1024):
            calc = compressed_covariance(n, 8., N, N//16)
            errors.append(np.max(abs(ref-calc)))
        print("Finite compression n=%.2f; maximum deviations from continuum" % n,
              " ".join("%.7f" % x for x in errors))
        assert errors[-1] < .01 and errors[-1] < errors[0]
    print("G2-G10: packet, transform, projection, determinant and spectral tests passed.")
