"""Deterministic finite tests of adaptive readout. Only NumPy is needed.

The correlated Gaussian examples are synthetic. The circuit reuses one
qubit. All averages over its continuous inputs use characteristic functions.
"""
import numpy as np
from math import pi


def coupling(m, n):
    """Construct X, D with Y=X+D and innovation D_i independent of both pasts."""
    diff = n-m
    idx = np.arange(len(m))
    tail = np.triu(abs(diff)*2.0**(idx[None, :]-idx[:, None]), 1).sum(axis=1)
    # Constants for the covariance examples below, whose diagonals are >= .8.
    r = np.diag(diff)**2/np.diag(m+n)+64*tail**2
    u = np.triu(diff, 1) + np.diag((np.diag(diff)-r)/2)
    v = np.diag(r)
    schur = v-u @ np.linalg.solve(m, u.T)
    assert np.linalg.eigvalsh(schur)[0] >= -1e-13
    assert np.linalg.eigvalsh(np.block([[m, u.T], [u, v]]))[0] >= -1e-13
    np.testing.assert_allclose(m+u+u.T+v, n, atol=2e-15, rtol=0)
    assert not np.tril(u, -1).any() and not np.tril(u+v, -1).any()
    assert np.all(r <= 64*(tail+abs(np.diag(diff)))**2)
    return m+u.T, r


def kernel(freq, m, n, cross):
    """E exp(-i freq[p] X + i freq[q] Y)."""
    x = np.einsum('ij,ij->i', freq @ m, freq)
    y = np.einsum('ij,ij->i', freq @ n, freq)
    return np.exp(freq @ cross @ freq.T - .5*(x[:, None]+y[None, :]))


def circuit(m, n, cross, r):
    """Projector paths give exact averaged states and overlap at each prefix."""
    amp = np.array([[1., .4j]], complex)/np.sqrt(1.16)
    freq = np.zeros((1, len(m)))
    rho = [amp.T @ amp.conj()]*3
    costs = []
    bound = 0.
    last = 1.
    old_gram = None
    for j in range(len(m)):
        a, p = .39+.27*j, np.exp(1j*(.1+1.31*j))
        basis = np.array([[np.cos(a), -np.sin(a)], [p*np.sin(a), p*np.cos(a)]])
        values = np.array([-.15-.04*j, .83-.03*j])
        op = (basis*values) @ basis.conj().T
        if j:
            assert np.linalg.norm(op @ prev - prev @ op) > .01
        prev = op
        b = np.array([np.trace(op @ op @ z).real for z in rho[:2]])
        costs.append(b)
        bound += r[j]*np.sqrt(b.prod())
        damp = (basis*np.exp(-r[j]*values**2/2)) @ basis.conj().T
        target = np.trace(damp @ rho[2])
        paths = []
        for k in range(2):
            projector = np.outer(basis[:, k], basis[:, k].conj())
            paths.append(amp @ projector.T)
        amp = np.vstack(paths)
        freq = np.tile(freq, (2, 1))
        freq[:, j] = np.repeat(values, len(freq)//2)
        ks = [kernel(freq, *args) for args in [(m,m,m), (n,n,n), (m,n,cross)]]
        rho = [amp.T @ v @ amp.conj() for v in ks]
        for z in rho[:2]:
            np.testing.assert_allclose(np.trace(z), 1., atol=1e-12, rtol=0)
            assert np.linalg.eigvalsh(z)[0] >= -1e-13
        overlap = np.trace(rho[2])
        assert abs(overlap-target) < 1e-12
        assert 2*abs(last-overlap) <= r[j]*np.sqrt(b.prod())+2e-12
        last = overlap
        # Derivative Gram matrix. Later operations preserve all prior entries.
        gram = freq.T @ (ks[0]*(amp.conj() @ amp.T)) @ freq
        if j:
            np.testing.assert_allclose(gram[:j,:j], old_gram, atol=1e-12, rtol=0)
        old_gram = gram[:j+1,:j+1]
        assert abs(gram[j,j]-b[0]) < 1e-12
    d2 = 2-2*last.real
    tv = abs(np.linalg.eigvalsh(rho[0]-rho[1])).sum()/2
    assert tv**2 <= d2+1e-12 and d2 <= bound+1e-12
    return np.array(costs), gram, tv, d2, bound


def cross_energy(gram):
    """Test the energy accounting algebra with a synthetic Hermitian kernel."""
    i = np.arange(len(gram))
    gap = i[None, :]-i[:, None]
    scales = np.exp(2*i)
    k = (.3*np.eye(len(i))+1j*.02*np.sign(gap)*np.exp(-2*abs(gap)))
    k *= scales[np.maximum.outer(i, i)]
    assert np.linalg.eigvalsh(k)[0] > 0
    pair = k*gram
    prefix = np.array([pair[:j,:j].sum().real for j in range(len(i)+1)])
    net = np.diff(prefix)/scales
    isolated = .3*np.diag(gram).real
    extra = 2*np.triu(pair, 1).sum(axis=0).real/scales
    np.testing.assert_allclose(net, isolated+extra, atol=1e-12, rtol=0)
    bound = .04/(np.exp(2)-1)*np.trace(gram).real
    assert abs(extra).sum() <= bound < isolated.sum()/2
    return abs(extra).sum(), bound


def probes():
    j = np.arange(6)
    gap = abs(j[:,None]-j[None,:])
    m = np.diag(1+.1*np.cos(j))+.006*(gap>0)*.15**(gap-1)
    for scale in (0., .005, .21, .6):
        n = m + scale*np.diag([.8, .009, -.2, .001, 1., 0.])
        n -= scale*.004*(gap>0)*.1**(gap-1)
        xy, r = coupling(m,n)
        b, gram, tv, d2, limit = circuit(m,n,xy,r)
        if scale:
            assert tv > 0 and abs(b[:,0]-b[:,1]).max() > 1e-8
        if not scale:
            cross, bound = cross_energy(gram)
            assert cross > 1e-9
            print("Energy prefix cross sum %.9f <= %.9f" % (cross, bound))
        print("Gaussian pair %.3f TV^2 %.9f <= overlap loss %.9f <= %.9f"
              % (scale, tv**2, max(d2, 0.), limit))


def dyadic():
    """Ordered uniform prior, with both smooth and sharp probability laws."""
    size = 256
    x = (np.arange(size)+.5)/size
    p = np.stack([.3+x, .5+np.cos(7*x)**2, .2+x**3], axis=1)
    p = p/p.sum(axis=1, keepdims=True)
    weights = np.zeros((size,size))
    width = size
    while width >= 2:
        for a in range(0, size, width):
            mid = a+width//2
            weights[a:mid,mid:a+width] += 4/(width*size)
        width //= 2
    assert np.all(weights*(x[None,:]-x[:,None]) <= 4/size**2)
    for law in [p, np.eye(2)[(x>.373).astype(int)], np.eye(size)]:
        use = law > 0
        mutual = (law[use]*np.log((law/law.mean(axis=0))[use])).sum()/size
        h2 = 2-2*np.sqrt(law) @ np.sqrt(law).T
        upper = np.sum(weights*h2)
        assert 0 < mutual <= upper+1e-12
        print("Dyadic information %.8f <= %.8f" % (mutual, upper))
    worst = 0.
    for cut in range(1,size):
        f = 1/np.sqrt(abs(x-cut/size))
        ratio = (f[:cut] @ weights[:cut,cut:] @ f[cut:])/np.mean(f*f)
        worst = max(worst, ratio)
        assert ratio <= 4*pi
    print("Weighted cuts %d, largest ratio %.8f <= 4*pi" % (size-1, worst))


if __name__ == '__main__':
    probes()
    dyadic()
