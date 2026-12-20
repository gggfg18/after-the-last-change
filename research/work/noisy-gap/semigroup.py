"""Finite numerical checks for one-clock.md, copies.md and surviving.md.

Run python -W error -B semigroup.py. These checks do not optimize over all
protocols. They test explicit channels, constructions and probability laws.
"""
import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
import numpy as np
from numpy.linalg import norm
from scipy.linalg import expm
from scipy.special import bdtr, gammaln, xlogy


def close(x, y, tol=2e-10):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def dagger(x):
    return x.conj().T


def anti(x):
    return (x - dagger(x)) / 2


def root(x):
    close(x, dagger(x))
    p, u = np.linalg.eigh(x)
    assert p.min() > -2e-12
    # Exact null spaces acquire tiny signed eigenvalues in diagonalization.
    return (u * np.sqrt(np.where(p < 1e-13, 0., p))) @ dagger(u)


def shuffle(x):
    """Row-major matrix units. J has output index first."""
    d = round(np.sqrt(len(x)))
    return x.reshape((d,) * 4).transpose(0, 2, 1, 3).reshape(x.shape)


def choi(channel):
    d = round(np.sqrt(len(channel)))
    j = shuffle(channel) / d
    close(np.trace(j.reshape((d,) * 4), axis1=0, axis2=2), np.eye(d) / d)
    close(root(j) @ root(j), j)
    return j


def lindblad(h, jumps):
    eye = np.eye(len(h))
    gen = -1j * (np.kron(h, eye) - np.kron(eye, h.T))
    for a in jumps:
        b = dagger(a) @ a
        gen += np.kron(a, a.conj()) - (np.kron(b, eye) + np.kron(eye, b.T)) / 2
    return gen


def clocks():
    eye = np.eye(2)
    jump = np.array([[0., 1.], [0., 0.]])
    phase = lindblad(0 * eye, [np.diag([1., -1.]) / np.sqrt(2)])
    reset = lindblad(0 * eye, [jump, np.diag([0., 1.])])
    driven = lindblad(np.array([[0., .65], [.65, .3]]), [jump])
    # Two successive unit-rate decays give the t exp(-t) Jordan term.
    e = np.eye(3)
    cascade = lindblad(np.diag([0., .7, 1.1]),
                       [np.outer(e[i], e[j]) for i, j in
                        [(0, 1), (1, 2), (1, 1), (2, 2)]])
    return phase, reset, driven, cascade


def info(rows, prior):
    mean = prior @ rows
    return prior @ xlogy(rows, rows).sum(axis=1) - xlogy(mean, mean).sum()


def single():
    phase, reset, driven, cascade = clocks()
    # A1: exact Fuchs-Caves measurement on full-rank Choi states.
    a, b = (choi(expm(t * driven)) for t in (1.2, 2.4))
    ra, rb = root(a), root(b)
    inv = np.linalg.inv(ra)
    m = inv @ root(ra @ b @ ra) @ inv
    close(m @ a @ m, b)
    basis = np.linalg.eigh(m)[1]
    rows = np.array([np.diag(dagger(basis) @ x @ basis).real for x in (a, b)])
    overlap = np.sqrt(rows[0] * rows[1]).sum()
    close(overlap, np.linalg.svd(ra @ rb, compute_uv=False).sum())
    d2 = norm(ra - rb)**2
    assert overlap**2 <= 1 - d2/2 + 1e-12
    assert d2/8 <= info(rows, np.array([.5, .5])) <= 8*d2

    # A4-A5, E4: rank-deficient limits with and without leakage.
    for gen, kind in [(phase, "phase"), (reset, "reset"), (cascade, "cascade")]:
        d = round(np.sqrt(len(gen)))
        limit = np.zeros((d*d, d*d))
        if kind == "phase":
            limit[0, 0] = limit[-1, -1] = 1
        else:
            limit[0] = np.eye(d).ravel()
        j0 = choi(limit)
        r0 = root(j0)
        outside = np.diag(np.diag(j0) == 0).astype(float)
        for t in (3., 5., 7., 9.):
            p = np.exp(-t)
            j = choi(expm(gen * t))
            if kind != "cascade":
                close(j, p*choi(np.eye(4)) + (1-p)*j0)
            leak = np.trace(outside @ j).real
            expected = {"phase": 0., "reset": p/2, "cascade": (2+t)*p/3}[kind]
            close(leak, expected)
            scale = {"phase": p*p, "reset": p, "cascade": (1+t)*p}[kind]
            dist2 = norm(root(j) - r0)**2
            assert .1*scale < dist2 < 3*scale
            assert dist2 + 1e-12 >= max(leak, norm(j-j0)**2/4)
            for dt in (.003, .17, .9):
                other = choi(expm(gen * (t+dt)))
                assert norm(root(j)-root(other)) < 3*np.sqrt(scale)*dt
    print("A1, A4-A5, E4: Choi measurement, leakage, Jordan decay and local slopes passed.")


def transfer(v, w):
    return np.einsum("ika,jkb->abij", v.conj(), w).reshape(len(v), -1)


def kraus(j):
    d = round(np.sqrt(len(j)))
    return np.sqrt(d)*root(j).T.reshape(d*d, d, d)


def corrected_pair(j, other, limit, twist=False):
    """E2: construct both corrections, then dilate the contraction."""
    v, w, k = map(kraus, (j, other, limit))
    m, d, _ = v.shape
    dist = norm(root(j)-root(other))
    if twist:
        # Optional O(D) environment gauge to force a first-order skew error.
        w = w*np.exp(1j*dist*np.linspace(.3, 1., m))[:, None, None]
    env, eye = np.eye(m), np.eye(d)
    t, t0 = transfer(v, w), transfer(k, k)
    pinv = np.linalg.pinv(t, rcond=1e-9)
    p0 = t0 @ np.linalg.pinv(t0, rcond=1e-9)
    close(t @ pinv, p0, 2e-8)

    def apply(z):
        return (t @ z.ravel()).reshape(d, d)

    # Solve the real system anti(T(anti(X))) = -anti(T(I)).
    flipped = t.reshape(m, m, m).swapaxes(1, 2).reshape(t.shape)
    a = np.hstack((t-flipped, 1j*(t+flipped))) / 2
    a = (a - a.reshape(d, d, -1).swapaxes(0, 1).conj().reshape(a.shape)) / 2
    b = -anti(apply(env)).ravel()
    if twist:
        assert norm(b) > .1*dist
    sol = np.linalg.lstsq(np.vstack((a.real, a.imag)), np.r_[b.real, b.imag],
                          rcond=1e-9)[0]
    y = anti((sol[:m*m]+1j*sol[m*m:]).reshape(m, m))
    close(anti(apply(env+y)), 0)
    correction = (pinv @ (eye-apply(env+y)).ravel()).reshape(m, m)
    assert norm(y) < 10*dist and norm(correction) < 10*dist**2
    z = env+y+correction
    close(apply(z), eye)
    c = 1+12*dist**2
    assert norm(z, 2) <= c
    z /= c
    h = root(env-dagger(z) @ z)
    v2 = np.concatenate([v, np.zeros_like(v)])
    w2 = np.einsum("ij,jab->iab", np.vstack([z, h]), w)
    for arr, target in [(v2, j), (w2, other)]:
        vec = arr.reshape(2*m, m).T
        close(vec @ dagger(vec)/d, target)
        close(dagger(arr.reshape(-1, d)) @ arr.reshape(-1, d), eye)
    close(dagger(v2.reshape(-1, d)) @ w2.reshape(-1, d), eye/c)
    return v2, w2, c


def two_uses(v, w, c):
    # A common unitary can entangle the first output with a retained qubit.
    d = v.shape[-1]
    rng = np.random.default_rng(25311)
    x = rng.normal(size=(d*2, d*2, 2))
    u = np.linalg.qr(x[..., 0] + 1j*x[..., 1])[0]
    psi = u[:, 0].reshape(d, 2)

    def query(k):
        state = np.einsum("iab,bq->iaq", k, psi)
        state = (state.reshape(len(k), -1) @ u.T).reshape(len(k), d, 2)
        return np.einsum("jab,ibq->ijaq", k, state)

    close(np.vdot(query(v), query(w)), c**-2)


def adaptive():
    for gen in clocks():
        limit = choi(expm(90*gen))
        for t in (3., 5., 7.):
            j, other = (choi(expm(x*gen)) for x in (t, t+.7))
            for twist in (False, True):
                two_uses(*corrected_pair(j, other, limit, twist))
    print("E2-E3: 24 canonical or twisted dilation pairs and two-query overlaps passed.")


def binomial(n, p):
    k = np.arange(n+1)
    logterm = gammaln(n+1.) - gammaln(k+1.) - gammaln(n-k+1.)
    pmf = np.exp(logterm + xlogy(k, p) + xlogy(n-k, 1-p))
    return pmf / pmf.sum()


def sampling():
    # E3 and E6: actual binomial observations, with different copy scales.
    for gen, stationary, power in [(clocks()[0], .5, 2), (clocks()[1], 0., 1)]:
        for u in (3., 4.):
            signal = np.exp(-u)
            p = stationary + (1-stationary)*signal
            q = stationary + (1-stationary)*signal*.4
            a, b = (choi(expm(t*gen)) for t in (u, u-np.log(.4)))
            d2 = norm(root(a)-root(b))**2
            for n in (1, 64, 16384):
                rows = np.stack([binomial(n, p), binomial(n, q)])
                tv = np.abs(rows[0]-rows[1]).sum()/2
                assert 1-np.exp(-n*d2/4)-1e-10 <= tv
                assert tv <= np.sqrt(1-(1+12*d2)**(-2*n))+1e-10
                assert info(rows, np.array([.5, .5])) > .01*min(1., n*d2)
            for n in (2**22, 2**24):
                vals = np.arange(np.sqrt(q), np.sqrt(p), 7/np.sqrt(n))
                # Exact CDF probabilities of nearest-square-root decoding.
                cuts = np.floor(n*((vals[1:]+vals[:-1])/2)**2).astype(np.int64)
                right = np.r_[bdtr(cuts, n, vals[:-1]**2), 1.]
                left = np.r_[0., bdtr(cuts, n, vals[1:]**2)]
                assert (right-left).min() > .9
                assert .015 < len(vals)/np.sqrt(n*signal**power) < .1
    print("E1, E3, E6: binomial discrimination and square-root grid decoding passed.")


def rotating(t, limit=False, omega=3.):
    # Two protected sectors {0,1} and {2,3}, with independent gaps 2 and omega.
    # Sector dephasing has rate 1/3. Level 4 decays into level 0 at rate 1/3.
    p = 0. if limit else np.exp(-t/3)
    v = np.exp(-1j*t*np.array([0., 2., 0., omega, 0.]))
    v[4] *= np.sqrt(p)
    blocks = np.zeros((3, 25), complex)
    blocks[[0, 0, 1, 1, 2], np.arange(5)*6] = v
    full = blocks.sum(axis=0)
    j = p*np.outer(full, full.conj()) + (1-p)*blocks.T @ blocks.conj()
    j[4, 4] += 1-p
    return j/5


def support(j):
    p, u = np.linalg.eigh(j)
    return (u*(p > 1e-10)) @ dagger(u)


def permanent():
    e = np.eye(5)
    gen = lindblad(np.diag([0., 2., 0., 3., 0.]),
                   [a/np.sqrt(3) for a in (np.diag([1., 1., 0., 0., 0.]),
                                          np.diag([0., 0., 1., 1., 0.]),
                                          np.diag([0., 0., 0., 0., 1.]),
                                          np.outer(e[0], e[4]))])
    spec = np.linalg.eigvals(gen)
    close(np.unique(np.rint(spec.imag[abs(spec.real) < 1e-10])), [-3, -2, 0, 2, 3])
    projection = 5*shuffle(rotating(0., True))
    close(projection @ projection, projection)
    for t in (7.1, 12.4, 21.7):
        j, limit = rotating(t), rotating(t, True)
        close(choi(expm(gen*t)), j)
        close(projection @ (5*shuffle(j)), 5*shuffle(limit))
        close(rotating(t+2*np.pi, True), limit)
        close(np.linalg.eigvalsh(limit)[-3:], [.2, .4, .4])
        corrected_pair(j, rotating(t+2*np.pi), limit)
        corrected_pair(j, limit, limit)
    # F3: replace the second gap by sqrt(2), approximate a 7 by 7 grid.
    m = 6
    grid = 2*np.pi*np.arange(m+1)/(m+1)
    for alpha in grid:
        times = alpha/2 + np.pi*np.arange(40, 4136)
        for beta in grid:
            t = times[np.argmin(abs(np.exp(1j*(np.sqrt(2)*times-beta))-1))]
            for theta in (2*t-alpha, np.sqrt(2)*t-beta):
                assert abs(np.exp(1j*np.arange(m+1)*theta).mean())**2 > .99998
    print("F2-F4: moving Choi support, same-phase dilations and two-frequency grid passed.")


def phase_readout(theta, ell, size):
    # The sine state and a finite covariant phase POVM.
    a = np.arange(ell+1)
    amp = np.sqrt(2/(ell+2))*np.sin(np.pi*(a+1)/(ell+2))
    return abs(np.fft.fft(amp*np.exp(1j*a*theta), size))**2/size


def recover_cycles():
    # F5: no transition at the base frequency 1. Subtract two independent
    # phase outcomes on the same circular grid and track leakage readout.
    for ell in (15, 64, 255, 1024):
        size = 4*(ell+2)
        angles = 2*np.pi*np.arange(size)/size
        for t in (11.53, 20.22, 31.14):
            r2, r3 = (phase_readout(k*t, ell, size) for k in (2, 3))
            c = np.cos(np.pi/(ell+2))
            close(r2.sum(), 1.)
            close(r2 @ np.exp(1j*(angles-2*t)), c)
            estimate = np.fft.ifft(np.fft.fft(r3)*np.fft.fft(r2).conj()).real
            close(estimate.sum(), 1.)
            delta = angles-t
            cost = abs(np.exp(1j*delta)-1)**2
            close(estimate @ cost, 2*(1-c*c))
            leak = np.exp(-t/3)/5
            observed = leak + .4*(np.sin(delta)**2+np.sin(1.5*delta)**2)
            for index in (0, size//7, size//2):
                outside = np.eye(25)-support(rotating(angles[index], True))
                close(np.trace(outside @ rotating(t)), observed[index])
            assert estimate @ (np.sqrt(observed)-np.sqrt(leak))**2 < 26/ell**2

    # b(t) from the matrices, using 4pi-separated windows inside unit cells.
    # Check exact finite-budget risk bounds for the three measurements.
    for n in (2**44, 2**52, 2**60):
        u = 12.
        step = 4*np.pi
        x = n*np.exp(-u/3)
        count = int(1.5*np.log(x)/step)
        assert count >= 3
        ranges = []
        for i in range(count):
            start = u+i*step
            assert n*np.exp(-start/3) >= np.sqrt(x)
            values = []
            for t in np.linspace(start, start+.8, 9):
                j, ref = rotating(t), rotating(t, True)
                outside = np.eye(25)-support(ref)
                leak = np.trace(outside @ j).real
                p = np.exp(-t/3)
                close(leak, p/5)
                b = norm(j-ref) + np.sqrt(leak)
                close(b, p*np.sqrt(10+8*p)/5 + np.sqrt(p/5))
                values.append(b)
            # The closed formula above is increasing in p, decreasing in t.
            assert np.all(np.diff(values) < 0)
            ranges.append((values[-1], values[0]))
        sep = min(a[0]-b[1] for a, b in zip(ranges, ranges[1:]))
        assert sep > 0
        # Allocate n/4 to each angle, n/4 to tomography, n/4 to leakage.
        # Tomography uses 25^2 settings. Each off-diagonal component has
        # variance <= (1+1/4+1/4)/(4*shots) by independent settings.
        shots = (n//4)//625
        tomo = (25 + 2*25*24*1.5)/(4*shots)
        chord = 2*(np.pi/(n//4+2))**2
        # Both reference change and sqrt(leakage) change are bounded by
        # 3 times the base-frequency chord length for these two sectors.
        risk = 4*(tomo + 18*chord + 4/n)
        assert 4*risk/sep**2 < .04
        # Nearest-angle decoding inside a short arc, spacing 320/n.
        assert np.pi**2*chord/(320/n)**2 < .04
    print("F5: sine POVM, Bezout recovery, leakage and separated-cycle risk bounds passed.")


if __name__ == "__main__":
    single()
    adaptive()
    sampling()
    permanent()
    recover_cycles()
