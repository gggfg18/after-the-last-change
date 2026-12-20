"""Finite, deterministic checks for dense.md. Run with Python 3 and NumPy."""
import numpy as np
from numpy.linalg import norm

rng = np.random.default_rng(16245)
quad, weights = np.polynomial.legendre.leggauss(24)
rule, freqw = np.polynomial.legendre.leggauss(120)
omega = 1 + rule
# Smooth even plateau, 1 for |omega| <= 1 and 0 for |omega| >= 2.
chi = np.ones_like(rule)
a = rule[rule > 0]
left = np.exp(-1 / a)
right = np.exp(-1 / (1 - a))
chi[rule > 0] = right / (left + right)
weights_f = freqw * chi / np.pi


def vector(n):
    v = rng.standard_normal(n) + 1j * rng.standard_normal(n)
    return v / norm(v)


def test_path(times, size=8, check_kernel=False):
    e = vector(size)
    xi = vector(size)
    E = rng.uniform(-1, 1, size)
    Q = np.outer(e, e.conj())
    P = np.eye(size) - Q
    H0 = (P * E) @ P + (Q * E) @ Q
    lam, V = np.linalg.eigh(H0)
    w0 = P @ vector(size)
    g = V.conj().T @ w0
    v = P @ (E * e)
    w = lambda t: V @ (np.exp(-1j * lam * t) * g)
    free = lambda t, a0: np.exp(-1j * E * t) * a0

    h = np.diff(times)
    state = free(times[0], xi)
    overlap = np.vdot(w(times[0]), state)
    predicted = overlap
    jumps, times_q, xs_q, qw = [], [], [], []
    total_L, loss = 0., 0.
    for j, step in enumerate(h):
        t = times[j]
        before = state.copy()
        state = P @ state
        jumps.append(state if j == 0 else state - before)
        assert abs(np.vdot(w(t), state) - np.vdot(w(t), before)) < 1e-11
        assert abs(np.vdot(e, state)) < 1e-12
        d = step * (quad + 1) / 2
        ww = weights * step / 2
        zs = np.exp(-1j * d[:, None] * E) * state
        y = zs @ e.conj()
        wt = (np.exp(-1j * (t + d[:, None]) * lam) * g) @ V.T
        predicted -= 1j * np.sum(ww * (wt.conj() @ v) * y)
        first_term = np.sum(ww * abs(y)**2)
        total_L += first_term
        state = free(step, state)
        end_loss = abs(np.vdot(e, state))**2
        loss += end_loss
        assert first_term <= 2 * step * end_loss / 3 + step**5 / 60 + 1e-12
        assert abs(np.vdot(w(times[j + 1]), state) - predicted) < 1e-10
        times_q.extend(t + d)
        xs_q.extend(y)
        qw.extend(ww)
    assert loss <= 1 + 1e-11
    assert total_L <= (2 * max(h) / 3 + np.sum(h**5) / 60) + 1e-11
    jumps = np.vstack(jumps + [-state])
    assert np.sum(abs(jumps)**2) <= 2 + 1e-11
    assert abs(np.sum(abs(jumps)**2) - 2 * norm(jumps[0])**2) < 1e-11
    for t in list(times) + [times[-1] + .3, times[0] - .5]:
        y = np.sum(np.exp(-1j * (t-times[:,None]) * E)
                   * jumps * (times[:,None] <= t), axis=0)
        assert abs(np.vdot(e, y)) < 1e-11

    if check_kernel:
        # At a cut use the post-jump value. Compare the compact piecewise
        # integral to the sum of convolutions of free cut half-axes.
        # Integrate the two compensating halves together, only over the path.
        tt = np.array(times_q)
        qy = np.array(qw) * np.array(xs_q)
        for s in times[::3]:
            sigma = .65
            kernel = np.cos((s-tt[:,None]) * omega / sigma) @ weights_f / sigma
            val = np.sum(kernel * qy)
            # Fourier representation of each cut exponential on [tau_j,end].
            # np.sinc uses radians / pi.
            amps = np.zeros(2 * len(omega), complex)
            nu = np.r_[omega, -omega] / sigma
            for j, tau in enumerate(times):
                delta = times[-1] - tau
                psi = (nu[:,None] + E) * delta / 2
                mean = np.exp(-1j * psi) * np.sinc(psi / np.pi)
                amps += delta * np.exp(1j*nu*(s-tau)) * (mean @ (e.conj()*jumps[j]))
            other = np.dot(np.tile(weights_f, 2), amps) / (2*sigma)
            assert abs(val - other) < 1e-11


def rotation_check():
    # A finite midpoint discretization. The two-dimensional cluster is located
    # by minimizing the two smallest singular values of I+W simultaneously.
    E = np.concatenate([c + np.linspace(-.008, .008, 5) for c in [-1., 0., 1.]])
    e = np.ones(len(E)) / np.sqrt(len(E))
    ident = np.eye(len(E))
    P = ident - np.outer(e,e)
    lam, V = np.linalg.eigh((P * E) @ P)
    gamma = lam[np.argmin(abs(lam - 1/np.sqrt(3)))]
    assert abs(np.mean(1/(E-gamma))) < 1e-10
    h = .18
    phase = np.exp(-1j*h*E)
    def defect(r):
        return ident + ((V*np.exp(-1j*r*lam)) @ V.T) * phase
    def cost(r):
        return norm(np.linalg.svd(defect(r),compute_uv=False)[-2:])
    lo, hi = np.pi/gamma - .4, np.pi/gamma + .1
    for _ in range(84):
        l, r = (2*lo+hi)/3, (lo+2*hi)/3
        if cost(l) < cost(r):
            hi = r
        else:
            lo = l
    r = (lo+hi)/2
    _,s,vh = np.linalg.svd(defect(r))
    assert s[-2] < 1e-11 and s[-3] > .1
    basis = vh[-2:].conj().T
    a,b = e @ basis
    y = basis @ np.array([b,-a])
    y /= norm(y)
    assert abs(e @ y) < 1e-11 and abs(e @ (phase*y)) < 1e-11
    wave = np.exp(-1j*h*(quad[:,None]+1)*E/2)*e
    integral = lambda v: h/2*np.dot(weights,abs(wave@v)**2)
    c = integral(y)
    assert c > 1e-10
    n = 2**19
    repeated = np.linalg.matrix_power((P*np.exp(-1j*r*E/n)) @ P,n)
    state = y
    for _ in range(12):
        assert integral(state) > c/2
        state = repeated @ (phase*state)
    print("D9: isolated double rotation, endpoint return and 12 dense cycles passed.")


def main():
    k = np.arange(1, 49, dtype=float)
    assert abs(np.sum(2**(k-1)*4**(-k)) - .5) < 1e-13
    assert abs(np.sum(2**(k-1)*4**(-k)*k*np.log(4)) - np.log(4)) < 5e-13
    print("D1-D3: Smith-Volterra measure and complement entropy verified.")
    count = 0
    for i in range(28):
        if i < 4:
            scales = np.repeat(.015 * (i+1), 31)
        elif i < 14:
            scales = np.exp(rng.uniform(-8, .3, size=15))
        else:
            scales = np.arange(1, 31, dtype=float)**(-.25)
        test_path(29. + np.r_[0., np.cumsum(scales)], check_kernel=(i < 7))
        count += len(scales)
    print(f"D4-D7: {count} free spans, 28 jump identities, 7 kernel tables.")
    C0, C1 = .46, .23
    for alpha in (0., .125, .5, 1., 2., 3.):
        times = [2.]
        for _ in range(250):
            step = rng.uniform(C1, C0) * (1 + times[-1])**(-alpha)
            times.append(times[-1] + step)
        ts = np.array(times)
        for t, h in zip(ts, np.diff(ts)):
            rs = np.sort(abs(ts - t) / h)
            upper = 1 + 2 * rs * h * (1 + t + rs*h)**alpha / C1
            assert np.all(np.arange(1, len(ts) + 1) <= upper + 1e-10)
    print("D8: 1500 varying-scale counting tests passed.")
    rotation_check()


if __name__ == "__main__":
    main()
