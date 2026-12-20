"""Two-pulse checks on a flat three-torus, in units hbar=c=1.

f is one L2-normalized real standing wave, k=2. Smear using dt dx,
not metric volume. Integrate the ordered triangles directly. The finite
grids check examples only, not the continuum or all-state arguments.
"""
import numpy as np
from numpy.polynomial.legendre import leggauss


def close(x, y, tol=2e-10):
    assert np.max(np.abs(x-y)) < tol, (x, y)


def sym(x, y):
    return x[..., 0]*y[..., 1] - x[..., 1]*y[..., 0]


def pulses(H, width, order):
    # Massless conformal KG with a=exp(Ht). Phase-space basis v(t)
    # has det(v,v')=a^{-3}, including the H=0 Minkowski limit.
    k = 2.
    def basis(t):
        b = np.exp(-H*t)
        eta = -np.expm1(-H*t)/H if H else t
        c, s = np.cos(k*eta), np.sin(k*eta)
        v = np.stack([c, s/k], axis=-1)*b[..., None]
        dv = np.stack([-k*s, c], axis=-1)*b[..., None]**2 - H*v
        close(sym(v, dv), b**3)
        return v, dv

    def bump(z):
        return np.exp(-1/(1-z*z))

    x, w = leggauss(order)
    norm = w @ bump(x)
    # y < x, both in (-1,1). Include the integration Jacobian.
    y = -1 + (1+x[:, None])*(1+x[None, :])/2
    wy = w[None, :]*(1+x[:, None])/2

    def window(center, early=None):
        def weighted(z):
            t = center + width*z
            v, dv = basis(t)
            g = bump(z)/norm
            if early is not None:
                # q solves the homogeneous equation. Applying the
                # densitized KG operator to a rising cutoff times q
                # produces a smooth source representing the late mode.
                q, dq = sym(early, v), sym(early, dv)
                dg = -2*z*g/(width*(1-z*z)**2)
                g = np.exp(3*H*t)*((dg+3*H*g)*q+2*g*dq)
            return g[..., None]*v
        a = weighted(x)
        r = w @ np.sum(wy*sym(a[:, None, :], weighted(y)), axis=1)
        return w @ a, r

    f1, r1 = window(.20)
    f2, r2 = window(.32)
    e, re = window(-.12, f1)
    close(e, f1)
    c = sym(f1, f2)
    reference = re+r1+sym(e, f1)
    delta = re+r2+sym(e, f2)-reference
    close(delta, c+r2-r1)
    assert delta > 0 and c > 0
    if H:
        assert abs(r1-r2) > 1e-6
    else:
        close(r1, r2)
    return np.array([c, r1, r2, re, delta, *(f2-e)])


def probe(d, delta, D):
    # Prepare 2d-1 branches. The fixed reference phase has been removed.
    lam = np.sqrt(2*np.pi/(d*delta))
    n = np.arange(1-d, d)
    K = len(n)
    p = (d-np.abs(n))/d**2
    close(p.sum(), 1.)
    chirp = np.exp(-.5j*(lam*n)**2*delta)
    b = np.fft.fft(chirp[d-1:])/d
    close(np.abs(b), 1/np.sqrt(d))
    x = 2*np.pi*np.arange(1025)/1025
    z = np.exp(1j*np.outer(x, n))
    amp = z @ (p*chirp)
    kernels = (z*p) @ np.exp(2j*np.pi*np.outer(n, np.arange(d))/d)
    close(kernels.imag, 0.)
    assert kernels.real.min() > -2e-11
    close(kernels.sum(axis=1), 1.)
    close(kernels @ b, amp)
    close(np.max(np.abs(amp)**2), 1/d)
    # K random displacements of the same field can delete all off-diagonals.
    # Check the pinching bound also for a spectator entangled with the probe.
    G = (2*np.pi/K)*np.array([D[1], -D[0]])/(lam*(D @ D))
    u = np.exp(1j*sym(G, lam*D)*np.outer(n, np.arange(K)))
    dephase = u @ u.conj().T/K
    close(dephase, np.eye(K))
    psi = np.stack([np.cos(n), 1j*np.sin(n)], axis=1)*np.sqrt(p[:, None])
    rho = np.outer(psi, psi.conj())
    mixed = rho*np.kron(dephase, np.ones((2, 2)))
    assert np.linalg.eigvalsh(mixed-rho/K).min() > -2e-12
    error = .5-.25*np.sum(abs(np.linalg.eigvalsh(mixed-rho)))
    assert error >= .5/K-2e-12


if __name__ == "__main__":
    for H in (0., .7):
        prev = 1.
        for width in (.04, .02, .01):
            result = pulses(H, width, 144)
            close(result, pulses(H, width, 96), 5e-9)
            c, r1, r2, re, delta = result[:5]
            assert abs(r2-r1) <= prev+1e-13
            prev = abs(r2-r1)
            for d in (2, 4, 6, 10, 16, 32):
                probe(d, delta, result[5:])
            shift = r2-r1 if H else 0.  # Flat-space equality checked above.
            print(f"H={H:.1f} width={width:.2f} c={c:.8f} "
                  f"self2-self1={shift:.8f} corrected={delta:.8f}")
    print("6 smooth pulse pairs and 36 chirp, return and dephasing checks passed.")
