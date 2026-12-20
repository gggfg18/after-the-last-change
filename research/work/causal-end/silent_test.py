"""Check finite effects and support graphs. Finite trees cannot verify a law on
an infinite past, countable additivity at infinity, or existence of a last mark.
"""
import numpy as np
from scipy.linalg import solve_discrete_lyapunov


rng = np.random.default_rng(510623)


def close(x, y, tol=2e-11):
    assert np.linalg.norm(x-y) <= tol


def unitary(n):
    return np.linalg.qr(rng.normal(size=(n, n))+1j*rng.normal(size=(n, n)))[0]


def adj(k):
    return k.conj().T


def effect(ks, b):
    return sum(adj(k) @ b @ k for k in ks)


def require_positive(b):
    close(b, adj(b))
    assert np.linalg.eigvalsh(b)[0] >= -2e-11


def check_first_mark():
    # One dark level. A silent transition can also move active weight into it.
    # This distinguishes no future V from termination of the microscopic chain.
    d = 4
    eye = np.eye(d)
    z = unitary(d)
    dark = z[:, :1]
    live = z[:, 1:]
    p = dark @ adj(dark)
    l = unitary(3) @ np.diag([.72, .48, .32]) @ unitary(3)
    leak = .21 * unitary(3)[:1, :]
    g = np.eye(3)-adj(l) @ l-adj(leak) @ leak
    u = unitary(12)[:, :3] @ adj(np.linalg.cholesky(g)) @ adj(live)
    silent = [p + live @ l @ adj(live), dark @ leak @ adj(live)]
    visible = [u[:4, :], u[4:8, :]]
    stop = adj(u[8:, :]) @ u[8:, :]
    close(effect(silent + visible, eye) + stop, eye)
    probe = unitary(d)[:, :2]
    b = probe @ adj(probe)
    ket = unitary(d)[:, :1]
    rho = ket @ adj(ket)
    assert np.linalg.norm(stop @ b - b @ stop) > .02
    assert np.linalg.norm(effect(silent, effect(visible, b)) -
                          effect(visible, effect(silent, b))) > .005

    # Sum the active block in a separate basis by a Lyapunov solve.
    def active_sum(source):
        y = solve_discrete_lyapunov(adj(l), source)
        return live @ y @ adj(live)

    def summed(b0):
        return active_sum(adj(live) @ b0 @ live)

    next_effect = summed(effect(visible, eye))
    test_effect = summed(effect(visible, b))
    explicit_stop = summed(stop)
    infinite_s = p + active_sum(adj(leak) @ leak)
    close(next_effect + explicit_stop + infinite_s, eye)
    close(effect(silent, infinite_s), infinite_s)
    assert np.trace(infinite_s-p).real > .04
    assert np.trace(rho @ explicit_stop).real > .01
    for item in (next_effect, explicit_stop, infinite_s, infinite_s-p,
                 test_effect, next_effect-test_effect):
        require_positive(item)

    # Enumerate the silent Kraus tree forward and compare to effects pulled
    # back to the initial state. All bins are sums of nonnegative probabilities.
    tree = [rho]
    v, t, a, r = effect(visible, eye), effect(visible, b), stop, eye
    sv = np.zeros_like(rho)
    st = np.zeros_like(rho)
    sa = np.zeros_like(rho)
    for m in range(61):
        close(sv+sa+r, eye)
        for tail in (next_effect-sv, explicit_stop-sa, r-infinite_s, test_effect-st):
            require_positive(tail)
        if m == 10:
            assert np.linalg.norm(r-infinite_s) > 1e-11
        if m <= 9:
            close(np.trace(rho @ r), sum(np.trace(x) for x in tree))
            close(np.trace(rho @ a), sum(np.trace(x @ stop) for x in tree))
            for y, obs in ((t, b), (v, eye)):
                close(np.trace(rho @ y),
                      sum(np.trace(obs @ k @ x @ adj(k)) for k in visible for x in tree))
            tree = [k @ x @ adj(k) for k in silent for x in tree]
        sv += v
        st += t
        sa += a
        v, t, a, r = (effect(silent, w) for w in (v, t, a, r))
    close(sv, next_effect)
    close(st, test_effect)
    close(sa, explicit_stop)
    close(r, infinite_s)
    print('Silent quantum paths: depths 0..9, 61 positive sums, '
          'and persistent dark weight checked independently.')


def check_forced_silence():
    # An anchored finite sample CAN distinguish these laws. A count over
    # unanchored infinite histories is a different inference in the text.
    n = 12
    words = (np.arange(2**n)[:, None] >> np.arange(n)) & 1
    for m in range(1, n):
        keep = np.all(words[:, n-m:] == words[:, n-m-1:n-m], axis=1)
        forced = words.copy()
        forced[:, n-m:] = forced[:, n-m-1:n-m]
        hist = np.bincount(forced @ (1 << np.arange(n)), minlength=2**n)
        assert np.array_equal(hist, keep.astype(int)*2**m)
        assert keep.sum() == 2**(n-m)
        assert np.all(forced[:, n-m:] == forced[:, n-m-1:n-m])
    flip = np.array([[0., 1.], [1., 0.]])
    b = np.diag([.2, .9])
    for m in range(1, 32):
        prefix = sum(2.**(-k-1)*flip @ b @ flip for k in range(m))
        close(prefix, (1-2.**-m)*flip @ b @ flip)
    print('Anchored bit paths: 4096 words and all forced suffix lengths '
          '1..11 checked; no claim of equal finite conditional laws.')


def check_classes(d):
    """Compare reachability SCCs with stationary supports and bounded walks.

    A transition may have neither, either, or both labels. Distinct marks on
    one edge count as distinct channels. A terminal option is independent.
    """
    n = 1 << d
    powers = 1 << np.arange(d)
    subsets = ((np.arange(n)[:, None] & powers) != 0).astype(int)
    masks = np.arange(1 << (d*d))
    graphs = ((masks[:, None] >> np.arange(d*d)) & 1).reshape(-1, d, d)
    out = (graphs.sum(axis=2) > 0) @ powers
    # Nonempty paths only. The diagonal detects a silent cycle, including loops.
    reach = graphs.astype(bool)
    for k in range(d):
        reach |= reach[:, :, k:k+1] & reach[:, k:k+1, :]
    cycles = reach.diagonal(axis1=1, axis2=2) @ powers
    # Independent witness: d successive S steps, anywhere in the same class.
    walks = (np.linalg.matrix_power(graphs, d).sum(axis=2) > 0) @ powers
    lhs = np.zeros((len(graphs), n, n), dtype=np.int64)
    rhs = np.zeros_like(lhs)
    valid = np.zeros(len(graphs), dtype=np.int64)
    for j, g in enumerate(graphs):
        rel = reach[j] | np.eye(d, dtype=bool)
        classes = np.unique(rel & rel.T, axis=0)
        for flags, stop in enumerate(subsets):
            rows = g.sum(axis=1) + stop
            if np.any(rows == 0):
                continue
            valid[j] |= 1 << flags
            for c in classes:
                if np.any(stop[c]) or np.any(g[c][:, ~c]):
                    continue
                # Need a V source and an S cycle within this closed class.
                meets = (subsets @ c) > 0
                lhs[j] |= (1 << flags)*np.outer(meets, meets)
            # Independent check using the left fixed space of a substochastic
            # matrix. A positive diagonal identifies a supported recurrent
            # state. Off-diagonal support separates different recurrent blocks.
            p = g / rows[:, None]
            _, singular, vh = np.linalg.svd(np.eye(d)-p.T)
            basis = vh[singular < 1e-10]
            proj = basis.T @ basis
            pairs = (np.abs(proj) > 1e-9).astype(int)
            rhs[j] |= (1 << flags)*((subsets @ pairs @ subsets.T) > 0)
    union = masks[:, None] | masks[None, :]
    a = lhs[union, out[None, :], cycles[:, None]]
    b = rhs[union, out[None, :], walks[:, None]]
    assert np.array_equal(a, b)
    pop = np.array([i.bit_count() for i in range(1 << n)])
    total = int(pop[valid[union]].sum())
    assert total == (2*4**d - 1)**d
    hits = int(pop[a].sum())
    assert 0 < hits < total
    print(f'Marked support graphs d={d}: {hits}/{total} satisfy the '
          'closed-class criterion; independent stationary/walk test agrees.')


if __name__ == '__main__':
    check_first_mark()
    check_forced_silence()
    for dim in (1, 2, 3):
        check_classes(dim)
    print('Only finite algebra and support checks; infinite-history claims require proofs.')
