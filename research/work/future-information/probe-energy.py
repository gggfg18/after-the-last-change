"""Offline cross-checks for G1--G8. Run python -B -W error probe-energy.py.

Only NumPy is needed. G2--G6 use synthetic Gaussian covariance examples.
G7--G8 integrate the conformal FLRW kernel for a finite train of four probes.
"""
from math import exp, fsum, log, log1p, pi, sqrt
import numpy as np


def bump(t):
    """A smooth compactly supported switch and its analytic derivative."""
    x = (t-.5)/.34
    f = np.zeros_like(t)
    df = np.zeros_like(t)
    ok = abs(x) < 1
    y = 1-x[ok]**2
    f[ok] = np.exp(1-1/y)
    df[ok] = -2*x[ok]*f[ok]/(.34*y**2)
    return f, df


def injection():
    """Positive-frequency mode sum versus proper-time integral. w=1."""
    n = 8192
    t = np.arange(n)/n
    _, df = bump(t)
    cplus = np.mean(df**2)/(4*pi)
    for h, start in ((.15, 0.), (.65, 2.), (1.1, 4.)):
        a0 = exp(h*start)
        length = -np.expm1(-h)/(h*a0)
        eta = np.arange(n)*(length/n)
        elapsed = -np.log1p(-h*a0*eta)/h
        f, _ = bump(elapsed)
        coeff = np.fft.rfft(f)*(length/n)
        k = 2*pi*np.fft.rfftfreq(n, d=length/n)
        spectral = np.sum(k**2*abs(coeff)**2)*(2*pi/length)/(4*pi*pi)
        proper = np.mean(a0*np.exp(h*t)*df**2)/(4*pi)
        np.testing.assert_allclose(spectral, proper, rtol=1e-10)
        ratio = spectral/(a0*exp(h)*cplus)
        assert exp(-h) <= ratio <= 1
        print("G1 H=%.2f start=%.1f injected/(g^2 c+)=%.8f" % (h, start, ratio))


def label_bits(n):
    return (np.arange(1 << n)[:, None] >> np.arange(n-1, -1, -1)) & 1


def quantum(g, cov):
    """Evaluate the Gaussian characteristic function in the Z basis.
    Reverse to the X basis. In particular keep all inter-probe coherences.
    """
    bits = label_bits(len(g))
    z = (1-2*bits)*g
    dif = z[:, None, :]-z[None, :, :]
    quad = np.einsum('ijk,kl,ijl->ij', dif, cov, dif)
    rho_z = np.exp(-quad/2)/len(bits)
    h = (1-2*((bits @ bits.T) % 2))/sqrt(len(bits))
    rho = h @ rho_z @ h.T
    assert abs(np.trace(rho)-1) < 1e-12
    assert np.linalg.eigvalsh(rho)[0] > -1e-12
    return bits, rho


def reference(bits, r):
    return np.prod(np.where(bits, r, 1-r), axis=1)


def entropy(p):
    z = p[p > 0]
    return -np.dot(z, np.log(z))


def d_sigma(rho, ref):
    return -entropy(np.linalg.eigvalsh(rho))-np.dot(np.diag(rho), np.log(ref))


def moment4(g, variances, r):
    """Exact scalar fourth moment, including the large-coupling branch."""
    a = np.exp(-2*g**2*variances)
    c4 = (3+4*a+a**4)/8
    s4 = (3-4*a+a**4)/8
    cs = (1-a**4)/8
    return c4**2/(1-r)**2 + 6*cs**2/(r*(1-r)) + s4**2/r**2


def correlated_limit():
    """Stress test G2 at a singular covariance and the sharp norm threshold.

    In each of two disjoint pairs, both probes see the same random variable.
    Within each pair, equal couplings force equality in Gaussian Holder.
    """
    g = np.array([.2, .2, 1.1, 1.1])
    cov = np.kron(np.eye(2), np.ones((2, 2)))
    bits, rho = quantum(g, cov)
    r = np.minimum(.5, g**2)
    ref = reference(bits, r)
    kernel = rho/np.outer(ref, ref)**.25
    observed = log(np.trace(kernel @ kernel))
    bound = .5*np.log(moment4(g, np.ones(4), r)).sum()
    assert abs(observed-bound) < 1e-11
    assert d_sigma(rho, ref) <= observed+1e-12
    print("G2 sharp covariance threshold: D2=%.8f Holder=%.8f" % (observed, bound))


def probe_checks():
    rng = np.random.default_rng(10729)
    for g in (np.array([.03, .081, .19, .52]),
              np.array([.43, -.86, 1.25, .103])):
        n = len(g)
        vmax = 1.4
        r = np.minimum(.5, vmax*g**2)
        dist, states, outcome = [], [], []
        # A common joint measurement with 2*dim outcomes.
        mat = rng.normal(size=(2*(1 << n), 1 << n)) + 1j*rng.normal(
            size=(2*(1 << n), 1 << n))
        iso, _ = np.linalg.qr(mat)
        for h in (-.23, 0., .31):
            corr = h**np.abs(np.subtract.outer(np.arange(n), np.arange(n)))
            assert np.linalg.eigvalsh(corr)[-1] < 2
            v = rng.uniform(.6, vmax, n)
            cov = corr*np.sqrt(np.outer(v, v))
            bits, rho = quantum(g, cov)
            ref = reference(bits, r)
            loss = d_sigma(rho, ref)
            kernel = rho/np.outer(ref, ref)**.25
            renyi = log(np.trace(kernel @ kernel))
            fourth = moment4(g, v, r)
            assert np.all(fourth <= 1+24*r+1e-13)
            holder = .5*np.log(fourth).sum()
            assert loss <= renyi+1e-11 and renyi <= holder+1e-11
            assert holder <= 12*r.sum()+1e-11
            if h == 0.:
                independent = reference(bits, -.5*np.expm1(-2*v*g*g))
                np.testing.assert_allclose(rho, np.diag(independent), atol=1e-12)
            else:
                assert np.linalg.norm(rho-np.diag(np.diag(rho))) > 1e-6
            p = np.diag(iso @ rho @ iso.T.conj()).real
            q = abs(iso)**2 @ ref
            measured = np.dot(p, np.log(p/q))
            chi2 = log(np.sum(p*p/q))
            assert measured <= chi2+1e-12 and chi2 <= renyi+1e-12
            assert measured <= loss+1e-12
            # G4. Swap to a fixed reference unrelated to the actual row.
            common = np.array([.08, .04, .02, .01])
            new = d_sigma(rho, reference(bits, common))
            pm = np.diag(rho) @ bits
            delta = pm @ np.log(r/common)+(1-pm) @ np.log((1-r)/(1-common))
            assert abs(new-loss-delta) < 1e-11
            assert delta <= 2*common.sum()+r @ np.maximum(0., np.log(r/common))
            dist.append(loss)
            states.append(rho)
            outcome.append(p)
            print("G2-G4 h=%+.2f D=%.7f D2=%.7f Holder=%.7f" %
                  (h, loss, renyi, holder))
        avg = np.mean(states, axis=0)
        holevo = entropy(np.linalg.eigvalsh(avg))-np.mean(
            [entropy(np.linalg.eigvalsh(a)) for a in states])
        info = entropy(np.mean(outcome, axis=0))-np.mean([entropy(p) for p in outcome])
        assert info <= holevo+1e-11 and holevo <= np.mean(dist)+1e-11
        assert abs(holevo-np.mean(dist)+d_sigma(avg, ref)) < 1e-11


def first_minus():
    """G4. Sum the X-basis diagonal over all words with a given first minus."""
    r = np.array([.003, .0012, .0033, .007, .003, .0017])
    vmax, vmin = 1.5, .7
    v = np.linspace(vmin, vmax, len(r))
    g = np.sqrt(r/vmax)
    c = vmin/(2*vmax)
    assert sum(r) < c/6
    for h in (-.3, 0., .32):
        dif = np.abs(np.subtract.outer(np.arange(len(r)), np.arange(len(r))))
        corr = h**dif
        assert np.linalg.eigvalsh(corr)[-1] <= 2
        bits, rho = quantum(g, corr*np.sqrt(np.outer(v, v)))
        prob = np.diag(rho)
        p = -.5*np.expm1(-2*g*g*v)
        np.testing.assert_allclose(prob @ bits, p, atol=1e-13)
        pair = bits.T @ (bits*prob[:, None])
        np.fill_diagonal(pair, 0)
        assert np.all(pair <= 3*np.outer(r, r)+1e-13)
        first = (bits.cumsum(axis=1) == 1)*bits
        w = prob @ first
        assert abs(sum(w)+prob[0]-1) < 1e-12
        assert np.all(w >= c*r/2) and np.all(w <= p+1e-13)
        assert np.all(w >= p-np.tril(pair, -1).sum(axis=1)-1e-13)
        if h == 0:
            np.testing.assert_allclose(w, p*np.cumprod(np.r_[1, 1-p[:-1]]),
                                       atol=1e-13)
        print("G4 h=%+.2f first-hit mass=%.8f min(w/r)=%.6f" %
              (h, sum(w), min(w/r)))


def sparse():
    """G5. Independently enumerate hidden starts and first relative positions."""
    dates = (16, 64, 256, 1024)
    coupling = {n: .08/(j+1)**2 for j, n in enumerate(dates)}
    starts = list(range(8, 16))
    rows = []
    owner = {}
    for j in starts:
        row = np.zeros(dates[-1]+1)
        alive = 1.
        for i in range(1, len(row)):
            a = coupling.get(i+j, 0.)
            p = -.5*np.expm1(-2*a)
            row[i] = alive*p
            alive *= 1-p
            if row[i]:
                assert i not in owner
                owner[i] = j
        row[0] = alive  # no detected minus
        rows.append(row)
    rows = np.array(rows)
    info = entropy(rows.mean(axis=0))-np.mean([entropy(row) for row in rows])
    assert abs(info-(1-rows[0, 0])*log(len(starts))) < 1e-12
    # G6. Equal prior and random guessing on no click.
    m = len(starts)
    success = 1-rows[0, 0]*(1-1/m)
    lower = success*log(m*success)+(1-success)*log((1-success)/(1-1/m))
    assert lower <= info <= 16*sum(coupling.values())
    print("G5 finite erasure MI=%.8f G6 lower=%.8f" % (info, lower))
    # N_m=ceil(exp(m*m+2*m)), kept logarithmically. Restrict to pulses
    # m..4m. The number of hidden starts is at least N_m/4, so no huge
    # integer array is required. Test independent Gaussian pulses, v=V=1.
    eps = .1
    for m in (4, 16, 64, 256, 1024):
        log_no = fsum(log1p(.5*np.expm1(-2*eps/k**2))
                      for k in range(m, 4*m+1))
        hit = -np.expm1(log_no)
        first_only = -.5*np.expm1(-2*eps/m**2)
        log_choices = m*m+2*m-log(4)
        assert first_only*log_choices <= 1.5*eps
        assert hit*log_choices >= .6*eps*m
        print("G5 m=%4d single=%.6f tail=%.6f" %
              (m, first_only*log_choices, hit*log_choices))


def quadrature(order):
    """Integrate a normalized compact window in its proper-time support.
    The zero-rate variance uses X01's double integral on the real line.
    """
    nodes, weights = np.polynomial.legendre.leggauss(order)
    x, w = .5+.34*nodes, .34*weights
    f, df = bump(x)
    area = w @ f
    f, df = f/area, df/area
    diff = x[:, None]-x[None, :]
    slopes = np.divide(f[:, None]-f[None, :], diff,
                       out=np.zeros_like(diff), where=diff != 0)
    np.fill_diagonal(slopes, df)
    outside = 2*(w @ (f**2*(1/(x-.16)+1/(.84-x))))
    v0 = (w @ (slopes**2) @ w+outside)/(8*pi*pi)
    return x, w*f, v0


def frozen(k, window):
    """Constant-H variance after subtracting the Minkowski singularity."""
    x, wf, v0 = window
    diff = x[:, None]-x[None, :]
    np.fill_diagonal(diff, 1)
    correction = 1/diff**2-(k/(2*np.sinh(k*diff/2)))**2
    np.fill_diagonal(correction, k*k/12)
    return v0+wf @ correction @ wf/(4*pi*pi)


def flrw_cov(z, gamma, n, window, *, h=.65, b=1.15, d=1.7):
    """Full varying-H kernel. z=1+s, H(s)=h+b*z**(-gamma).
    Smooth equal-point subtraction is H^2/12 + H'/6.
    """
    x, wf, v0 = window
    nodes, weights = np.polynomial.legendre.leggauss(16)
    cov = np.empty((n, n))

    def integral(start, length):
        l = np.log1p(length/start)
        factor = l if gamma == 1 else np.expm1((1-gamma)*l)/(1-gamma)
        return h*length+b*start**(1-gamma)*factor

    for i in range(n):
        for j in range(i, n):
            u = z+i*d+x[:, None]
            v = z+j*d+x[None, :]
            y = np.minimum(u, v)
            length = abs(u-v)
            if i == j:
                np.fill_diagonal(length, 1.)
            conformal = np.zeros_like(length)
            for node, weight in zip(nodes, weights):
                conformal += weight*np.exp(-integral(y, .5*(1+node)*length))
            conformal *= length/2
            kernel = -np.exp(-integral(y, length))/conformal**2
            if i == j:
                kernel += 1/length**2
                zi = z+i*d+x
                local = h+b*zi**(-gamma)
                np.fill_diagonal(kernel, local**2/12-b*gamma*zi**(-1-gamma)/6)
            value = wf @ kernel @ wf/(4*pi*pi)
            cov[i, j] = cov[j, i] = value+(v0 if i == j else 0.)
    return cov


def root_and_derivative(m, deriv):
    """Sylvester solution in a basis diagonalizing the positive square root."""
    vals, q = np.linalg.eigh(m)
    assert vals.min() > 0
    b = np.sqrt(vals)
    root = (q*b) @ q.T
    v = q @ ((q.T @ deriv @ q)/(b[:, None]+b[None, :])) @ q.T
    np.testing.assert_allclose(v @ root+root @ v, deriv, atol=1e-12)
    return root, v


def speed_and_readout():
    window = quadrature(64)
    other = quadrature(96)
    h, b = .65, 1.15
    ref = flrw_cov(8., .5, 4, window)
    np.testing.assert_allclose(ref, flrw_cov(8., .5, 4, other), atol=1e-7, rtol=0)
    np.testing.assert_allclose(frozen(h, window), flrw_cov(1., .5, 1, window,
                                                         b=0)[0, 0], atol=1e-9, rtol=0)
    g = np.full(4, .74)
    k_grid = np.linspace(h, h+b, 41)
    means = np.array([exp(-2*g[0]**2*frozen(k, window)) for k in k_grid])
    assert (np.diff(means) < 0).all()
    for gamma in (.25, .5, .75):
        errors, sizes = [], []
        for z in (8., 32., 128.):
            m = flrw_cov(z, gamma, 4, window)
            dz = .001*z
            left = flrw_cov(z-dz, gamma, 4, window)
            right = flrw_cov(z+dz, gamma, 4, window)
            derivative = (right-left)/(2*dz)
            _, v = root_and_derivative(m, derivative)
            a, _ = root_and_derivative(left, derivative)
            c, _ = root_and_derivative(right, derivative)
            np.testing.assert_allclose(v, (c-a)/(2*dz), atol=1e-11, rtol=2e-5)
            sizes.append(z**(1+gamma)*np.linalg.norm(derivative, 2))
            bits, rho = quantum(g, m)
            states = [quantum(g, item)[1] for item in (left, right)]
            distance = .5*abs(np.linalg.eigvalsh(states[0]-states[1])).sum()
            assert 0 < distance <= np.linalg.norm(g)*np.linalg.norm(a-c, 2)+1e-12
            p = np.diag(rho)
            signs = 1-2*bits
            mu = p @ signs
            truth = np.exp(-2*g**2*np.diag(m))
            np.testing.assert_allclose(mu, truth, atol=1e-13)
            k = h+b*z**(-gamma)
            errors.append(z**(1+gamma)*abs(mu[0]-exp(-2*g[0]**2*frozen(k, window))))
            corr = m/np.sqrt(np.outer(np.diag(m), np.diag(m)))
            assert np.linalg.eigvalsh(corr)[-1] < 1.5
            # G3 applied to the conditional exponential moment of the X signs.
            weights = np.array([.17, -.22, .31, -.29])
            for scale in (-2., -.1, .2, 1.5):
                t = weights*scale
                log_mgf = log(p @ np.exp((signs-mu) @ t))
                holder = .5*np.log(np.cosh(t)**2+np.sinh(2*t)*mu
                                   +np.sinh(t)**2*(1+mu**4)/2).sum()-mu @ t
                assert log_mgf <= holder+1e-12 <= t @ t+2e-12
        assert max(errors) < 4*min(errors)
        assert max(sizes) < 4*min(sizes)
        print("G7-G8 gamma=%.2f scaled derivative %.7f..%.7f freeze %.7f..%.7f"
              % (gamma, min(sizes), max(sizes), min(errors), max(errors)))


def speed_integral():
    """Compare direct integration in log(z) with the split at z=B."""
    for gamma in (.25, .5, .75):
        for size in (8., 16., 32.):
            B = exp(size)
            a = .5-gamma
            exact = (size if not a else np.expm1(a*size)/a)+B**a/gamma
            # Integrate up to log(z)=size+140, leaving a negligible tail.
            width = 1/128
            x = np.arange(width/2, size+140, width)
            total = width*np.minimum(np.exp(a*x), np.exp(.5*size-gamma*x)).sum()
            assert abs(total/exact-1) < 2e-6
        print("G7 integral gamma=%.2f log(B)=32 value=%.7g" % (gamma, exact))


if __name__ == "__main__":
    injection()
    correlated_limit()
    probe_checks()
    first_minus()
    sparse()
    speed_and_readout()
    speed_integral()
