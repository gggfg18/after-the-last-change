"""Numerical examples for one local window and a compact zero-momentum packet.

Only numpy and Python's standard library. No fitting. Radius, oscillator
normalization and hbar are one. This tests readout on the three signal fields;
it does not simulate the compensating fields, gravity or a physical switch.
"""
from math import erfc, pi, sqrt

import numpy as np
from numpy.polynomial.legendre import leggauss


V = 2*pi*pi
C, PSTAR, B = .5, 2., .75
R, WIN = .7, .15
DELTA, PTR = .05, 1.
MASS2 = np.array([0., 1., 3.])
EPS = 1e-9


def bump(x):
    out = np.zeros_like(x)
    ok = abs(x) < 1
    out[ok] = np.exp(-1/(1-x[ok]**2))
    return out


def modes(n, order):
    """A real radial bump at Z; an initial velocity bump at the antipode in S."""
    loss = np.array([[1., -1., 0.], [-1., 2., -1.], [0., -1., 1.]])
    m2, U = np.linalg.eigh(loss)
    assert np.allclose(m2, MASS2) and np.allclose(U[2]**2, [1/3, 1/2, 1/6])
    assert np.allclose(U[2]*U[0], [1/3, -1/2, 1/6])
    l = np.arange(n)
    x, w = leggauss(order)
    x, w = (1+x)/2, w/2
    r = R*x
    g = bump(x)
    g *= C*sqrt(3*V)/(4*pi*R*(w@(g*np.sin(r)**2)))
    # Zonal harmonic sin((l+1)r)/(sqrt(V)*sin r). These represent all
    # occupied directions of this test, without a second multiplicity factor.
    gl = (4*pi*R/sqrt(V))*(np.sin(np.outer(l+1, r))@(w*g*np.sin(r)))
    assert abs(gl[0]/sqrt(3)-C) < EPS
    parseval = abs(gl@gl-4*pi*R*(w@(g*g*np.sin(r)**2)))
    assert parseval < 2e-8
    fl = PSTAR/C * (-1.)**l * gl
    om = np.sqrt(l[:, None]*(l[:, None]+2)+MASS2[None, :])
    ch = (np.cos(np.outer(om, WIN*x))@(w*bump(x))).reshape(om.shape)/(w@bump(x))
    # Even smooth time window of integral one. Nonzero modes are displaced
    # vacuum oscillators. Keep the free particle (l,j)=(0,0) separately.
    d = (gl[:, None]*U[2]*ch).ravel()
    shift = (fl[:, None]*U[0]).ravel()
    assert abs(d[0]*shift[0]-C*PSTAR) < EPS
    om, d, shift = om.ravel()[1:], d[1:], shift[1:]
    var = np.sum(d*d/(2*om))
    eta = C*C+d@d

    def rest(t):
        dq, dp = d*np.cos(om*t), d*np.sin(om*t)/om
        assert abs(C*C+dq@dq+(dp*om)@(dp*om)-eta) < EPS
        return float(dp@shift)

    # Opposite primitive drifts must cancel in a spacelike separated window.
    for t in (.25, .8, 1.4):
        assert t+WIN < pi-2*R and abs(C*PSTAR*t+rest(t)) < EPS
    return var, eta, rest


def cdf(x):
    return np.fromiter((erfc(-z/sqrt(2))*.5 for z in x), float, count=len(x))


def packet(t, N, width, q0=0.):
    """Grid on momentum, Q=i*d/dp. FFT applies exp(+i Q^2/(2t))."""
    dp = width/N
    p = (np.arange(N)-N//2)*dp
    psi = bump((p-PSTAR)/B)*np.exp(-1j*q0*p)
    psi /= np.linalg.norm(psi)  # includes the quadrature factor sqrt(dp)
    k = 2*pi*np.fft.fftfreq(N, dp)
    z = np.fft.ifft(np.fft.fft(psi)*np.exp(.5j*k*k/t))
    mass = abs(z)**2
    assert abs(mass.sum()-1) < EPS
    assert abs(p@mass-(PSTAR+q0/t)) < EPS
    # Verify Weyl expectation twice: spectral distribution and symmetric
    # translation in p. q0 != 0 detects a reversed chirp sign.
    shift = .25
    j = round(shift/dp)
    assert abs(j*dp-shift) < 1e-12
    phase = mass@np.exp(1j*shift*t*p)
    direct = np.vdot(psi[j:], np.exp(1j*shift*t*(p[j:]-shift/2))*psi[:-j])
    assert abs(phase-direct) < EPS
    # Actual leakage of a chirped packet is generally NOT zero. Bound
    # leakage beyond the support by the Taylor remainder in L2 (order 1).
    leak = mass[abs(p-PSTAR)>B].sum()
    q2 = np.fft.ifft(k*k*np.fft.fft(psi))
    assert leak <= np.vdot(q2, q2).real/(4*t*t)+1e-12
    return p, mass, phase


def readout(t, params, N, width):
    var, eta, rest = params
    p, prob, phase = packet(t, N, width)
    m = C*t*p+rest(t)
    sd = sqrt(var)
    # Error for +. Parity gives the same error for the - input. A sign
    # read after independent Gaussian pointer noise equals a smooth effect
    # on the original field. Its shape is fixed in t, unlike an age label.
    error = prob@cdf(-m/sd)
    s = sqrt(var+PTR**2)
    noisy = prob@cdf(-m/s)
    lo, hi = C*t*np.array([PSTAR-B-PSTAR*DELTA, PSTAR+B+PSTAR*DELTA])
    age_fail = prob@(cdf((lo-m)/s)-cdf((-lo-m)/s)+cdf((m-hi)/s)+cdf((-m-hi)/s))
    assert 0 <= error <= 1 and 0 <= noisy <= 1 and abs(age_fail) <= 1+1e-12
    # The fixed single Weyl contrast on the field (opposite means).
    u = .25/C
    contrast = 2*abs((phase*np.exp(1j*u*rest(t)-u*u*var/2)).imag)
    # Independent Gaussian read pointer of position variance PTR^2,
    # coupling exp(-i X p_b). Field energy only, excluding switch and pointer.
    cost = eta/(8*PTR**2)
    return np.array([error, noisy, age_fail, contrast, cost])


if __name__ == '__main__':
    p1 = modes(192, 192)
    p2 = modes(288, 256)
    assert abs(p1[0]-p2[0])+abs(p1[1]-p2[1]) < EPS
    packet(8, 65536, 256., q0=.8)
    print(f'Radial causal cancellation checked. c={C:.3f}, oscillator variance={p2[0]:.7f}, eta={p2[1]:.7f}')
    print('Illustration only: t  sign_error  Gaussian_error  noisy_age_failure  fixed_Weyl_gap  field_energy')
    for t in (4, 8, 16, 32, 64, 128, 256, 512):
        a = readout(t, p1, 65536, 256.)
        b = readout(t, p2, 196608, 384.)
        assert np.max(abs(a-b)) < 3e-8, (t, a, b)
        def rounded(v):
            return f'{v:.8f}' if v>=5e-9 else '<5e-9'
        print(f'{t:3d}', *(rounded(v) for v in b))
    assert max(b[:4]) < 1e-3
    print('Finite grids check the mechanism; superpolynomial decay is an analytic bound.')
