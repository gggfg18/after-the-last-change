"""Deterministic finite checks for appendix A. Only NumPy is required.

The first experiment uses finitely many synthetic bosonic modes and exact
coherent-state overlaps, without truncating Fock occupations. The others use
finite quadratures for the field windows, so they are not proofs of limits.
"""
from math import exp, pi
import numpy as np

close = np.testing.assert_allclose


def ledger(B, u):
    """Price the same increments by three routes, including tied endpoints."""
    D = np.exp(-u/2)
    p = D**2
    prefixes = B.cumsum(axis=0).cumsum(axis=1).diagonal().real
    delta = np.diff(np.r_[0., prefixes])
    net = p @ delta
    positive = p @ np.maximum(0., delta)
    abel = -np.diff(np.r_[p, 0.]) @ prefixes
    C = np.exp(-abs(u[:, None]-u[None, :])/2)
    close([abel, D @ (C*B) @ D], net, atol=1e-10, rtol=1e-11)
    diag = B.diagonal().real @ p
    assert -1e-10 <= net <= positive+1e-10
    assert positive <= diag*C.sum(axis=1).max()+1e-10
    differences = -np.diff(np.r_[p, 0.])
    bound = np.minimum(differences, np.r_[np.inf, differences[:-1]])
    assert net+1e-10 >= (bound @ B.diagonal().real)/4
    if np.diff(u).min() > 0:
        s = np.tanh(np.diff(u).min()/4)
        vals = np.linalg.eigvalsh(C)
        assert vals[0] >= s-1e-10 and vals[-1] <= 1/s+1e-10
        assert s*diag <= net+1e-10 and s*positive <= diag+1e-10
    return net, diag, prefixes


def circuits():
    rng = np.random.default_rng(109)
    n = 7
    freq = np.array([.2, .7, 1.2, 2.])
    c = .19*(rng.normal(size=(n, 4))+1j*rng.normal(size=(n, 4)))
    K = (c.conj()*freq) @ c.T
    assert np.max(abs(K.imag)) > .01
    alpha = np.zeros((1, 4), dtype=complex)
    state = np.array([[.6, .8j]])
    label = np.zeros((1, 0))
    b, e = [], []
    old = np.zeros((0, 0))
    for j in range(n):
        M = rng.normal(size=(2, 2))+1j*rng.normal(size=(2, 2))
        A = (M+M.T.conj())/3
        eig, vec = np.linalg.eigh(A)
        states, amplitudes, marks = [], [], []
        for a, v in zip(eig, vec.T):
            displacement = -1j*a*c[j]
            phase = np.exp(1j*(alpha.conj() @ displacement).imag)
            states.append((state @ v.conj()*phase)[:, None]*v[None, :])
            amplitudes.append(alpha+displacement)
            marks.append(np.column_stack((label, np.full(len(state), a))))
        alpha = np.vstack(amplitudes)
        state = np.vstack(states)
        label = np.vstack(marks)
        gram = alpha.conj() @ alpha.T
        norm = gram.diagonal().real/2
        overlap = np.exp(gram-norm[:, None]-norm[None, :])
        combined = (state.conj() @ state.T)*overlap
        close(combined.sum(), 1., atol=1e-12)
        energy_kernel = (alpha.conj()*freq) @ alpha.T
        e.append(np.sum(energy_kernel*combined).real)
        insert = label.T @ combined @ label
        close(insert[:-1, :-1], old, atol=1e-12)
        old = insert
        b.append(insert[-1, -1].real)
    B = K*insert
    assert np.linalg.eigvalsh(B).min() > -1e-11
    close(B.diagonal().real, K.diagonal().real*np.array(b), atol=1e-12)
    for u in (np.array([.0, .2, .2001, .7, 2., 3.1, 4.]),
              np.array([.0, .0, .2, .2, .2, .3, .3]), np.zeros(n)):
        net, diag, prefixes = ledger(B, u)
        close(e, prefixes, atol=2e-12)
        print("A1-A3 coherent paths=%d net=%.8f diagonal=%.8f" %
              (len(state), net, diag))


def bump(x):
    # Nonzero only in an interior subinterval. The plateau is an outer gap.
    z = (x-.5)/.43
    a = np.zeros_like(x)
    b = np.zeros_like(x)
    ok = abs(z) < 1
    v = 1-z[ok]**2
    a[ok] = np.exp(1-1/v)
    b[ok] = -2*z[ok]*a[ok]/(.43*v**2)
    return a, b


def cancellation():
    # Opposite scalar gates with displaced timing, integrated in proper time.
    t = np.arange(32768)/16384
    h = .6
    a, f = bump(t)
    z = (t-.5)/.43
    v = 1-z**2
    ok = v > 0
    f2 = np.zeros_like(t)
    f2[ok] = a[ok] * (4*z[ok]**2/v[ok]**4 - 2/v[ok]**2 -
                      8*z[ok]**2/v[ok]**3)/.43**2
    k11 = np.mean(np.exp(h*t)*f**2)/(2*pi)
    # Cauchy applied along translations, weighted by exp(h*t).
    growth = np.mean(np.exp(h*t)*f2**2)/(2*pi*h*k11)
    p1 = exp(-h)
    for shift in (1e-3, 1e-4, 1e-5):
        _, g = bump(t-shift)
        p2 = exp(-h*(1+shift))
        residue = np.mean(np.exp(h*t)*(g-f)**2)/(2*pi)
        net = (p1-p2)*k11+p2*residue
        ratio = net/(shift*h*p1*k11)
        assert -np.expm1(-h*shift)/(h*shift) <= ratio <= 1+growth*shift+1e-9
        print("A3 cancellation gap=%.0e ratio to leading term %.7f" %
              (shift, ratio))
    for n in (8, 16, 32):
        shifts = np.linspace(0., .02, n)
        g = np.stack([bump(t-s)[1] for s in shifts])
        B = (g*np.exp(h*t)) @ g.T / (2*pi*len(t))
        net, diag, _ = ledger(B, h*(1+shifts))
        assert .95 < net/diag/n < 1.
        print("A3 same-sign n=%d net/(n D)=%.7f" % (n, net/diag/n))


def windows(h):
    # A long predecessor followed by touching windows of very unequal widths.
    widths = np.array([2.1, .23, .025, .32, .016, .021, .037, .19, .03, .25, .54])
    ends = widths.cumsum()
    starts = ends-widths
    n = len(widths)
    m = 65536
    length = (ends[-1] if h == 0 else -np.expm1(-h*ends[-1])/h)
    eta = np.arange(m)*length/m
    t = eta if h == 0 else -np.log1p(-h*eta)/h
    u = h*ends
    a = np.exp(h*t)
    g, gp = bump((t[None, :]-starts[:, None])/widths[:, None])
    gp *= a/widths[:, None]
    dh = length/m
    k = np.arange(1, m//2+1)*(2*pi/length)
    pos = np.fft.rfft(g, axis=1)[:, 1:] * dh
    K = ((pos*k**2) @ pos.conj().T)/(2*pi*length)
    diag = np.sum(gp**2, axis=1)*dh/(4*pi)
    close(K.diagonal().real, diag, atol=2e-9, rtol=1e-7)
    A = K / np.sqrt(diag[:, None]*diag[None, :])
    ev = np.linalg.eigvalsh(A)
    assert ev[0] > .01 and ev[-1] < 2.000001
    # Complex insertions chosen to test imaginary cross terms.
    rng = np.random.default_rng(410)
    v = rng.normal(size=(n, 3))+1j*rng.normal(size=(n, 3))
    v[0] *= 6.
    B = K*(v.conj() @ v.T)
    b = np.sum(abs(v)**2, axis=1)
    net, diagonal, _ = ledger(B, u)
    assert net <= 2*diagonal+1e-6
    print("A4-A5 h=%.2f positive-frequency Gram range %.6f..%.6f net/D=%.7f" %
          (h, ev[0], ev[-1], net/diagonal))
    if h == 0:
        return
    alpha = .45
    eligible = widths <= alpha*np.log(2+starts)
    assert not eligible[0] and eligible[1:].all()
    unit = np.arange(int(np.ceil(ends[-1])))
    weight = (2+unit)**(-alpha*h)
    parts = np.stack([np.sum(g[:, (t>=k0) & (t<k0+1)]**4 *
                             a[(t>=k0) & (t<k0+1)], axis=1)*dh
                      for k0 in unit])
    target = weight @ np.sqrt(parts @ (b**2*eligible))
    cuts = np.unique(np.r_[u, u+1])
    mass = np.zeros(n)
    sliding = 0.
    grouped = 0.
    count = 0
    worst = 0.
    for l, r in zip(cuts, cuts[1:]):
        mid = (l+r)/2
        J = (mid-1 < u) & (u <= mid)
        if not J.any():
            continue
        first = np.flatnonzero(J)[0]
        mass += (r-l)*J
        cost = np.sum(B[np.ix_(J, J)]).real
        sliding += cost*(exp(-l)-exp(-r))
        grouped += (r-l)*(weight @ np.sqrt(parts @ (b**2*(J & eligible))))
        # Rotate the first inserted vector to a real axis as in A6.
        Q = np.linalg.qr(v[first].conj()[:, None], mode="complete")[0]
        z = v[J].conj() @ Q.conj()
        assert np.max(abs(z[0].imag)) < 1e-12
        G = pos[J].T @ z
        U = pos[J].T @ z.imag
        opposite = pos[J].conj().T @ z
        a1 = np.sum(k[:, None]*abs(G)**2)
        a2 = np.sum(k[:, None]*abs(opposite)**2)
        close(a1, a2, rtol=1e-7, atol=1e-8)
        assert np.sum(k[:, None]*abs(U)**2) <= np.sum(
            k[:, None]*abs(U)*abs(G))+1e-7*a1
        for omit in (False, True):
            q = J.copy()
            if omit:
                q[first] = False
            if not q.any():
                continue
            left = ends[first] if omit else starts[first]
            right = ends[np.flatnonzero(J)[-1]]
            L = (exp(-h*left)-exp(-h*right))/h
            mask = (t >= left) & (t < right)
            density = b[q] @ (g[q][:, mask]**2)
            anchor = np.sum(density*a[mask]/(right-t[mask]))*dh
            # Test the proper-time right endpoint and the L4 grouping.
            local = np.sum(np.sqrt(parts @ (b**2*q)))
            worst = max(worst, anchor/(L*cost), local/(L*cost))
            count += 1
    close(mass, np.ones(n), atol=1e-10)
    assert target <= grouped+1e-10
    assert sliding <= (1+exp(-.5))**2*net+1e-9
    assert 0 < worst < 1e4
    print("A6-A7 tested intervals=%d largest normalized local value %.6f" %
          (count, worst))
    print("A7 weighted L4 squared %.6f <= grouped %.6f" % (target, grouped))


if __name__ == "__main__":
    circuits()
    cancellation()
    windows(0.)
    windows(.4)
