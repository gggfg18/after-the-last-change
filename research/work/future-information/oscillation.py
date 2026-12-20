"""Finite checks of the Walsh and mixed-radix constructions, using NumPy.

The response F(H) = exp(-H) and the Gaussian covariance are synthetic.
These tests do not substitute them for the physical FLRW kernel.
"""
from math import prod, sqrt, exp
import numpy as np


def walsh():
    """One correlated Gaussian window per channel, with a reused register."""
    n = 32
    w = np.ones((1, 1))
    while len(w) < n:
        w = np.block([[w,w], [w,-w]])
    np.testing.assert_array_equal(w @ w.T, n*np.eye(n))
    h, eps = .4, .12
    levels = h+.5*eps*(1+w[1:])
    # Use g=1 and Var(X_i)=2H_i. Average exp(-i X_i) exactly.
    mean_amp = np.sum(w[1:]*np.exp(-levels), axis=1)/n
    lower = .25*(exp(-h)-exp(-h-eps))**2
    np.testing.assert_allclose(mean_amp**2, lower, atol=1e-14, rtol=0)
    lag = abs(np.subtract.outer(np.arange(n),np.arange(n)))
    sd = np.sqrt(2*levels)
    cov = sd[:,:,None]*sd[:,None,:]*.25**lag
    assert np.linalg.eigvalsh(cov).min() > 0
    rho = np.exp(-levels[:,:,None]-levels[:,None,:]+cov)/n
    laws = np.einsum('ki,aij,kj->ak', w,rho,w)/n
    np.testing.assert_allclose(laws.sum(axis=1), 1, atol=1e-13, rtol=0)
    assert laws.min() > 0
    success = np.diag(laws[:,1:])
    assert success.min() >= lower-1e-14
    mi = (laws*np.log(laws/laws.mean(axis=0))).sum(axis=1).mean()
    assert mi >= success.mean()*np.log(n-1)-np.log(2)
    print("Walsh n=%d minimum success %.9f >= %.9f, MI %.9f" %
          (n,success.min(),lower,mi))


def multiscale(ms):
    """Compare direct shifts on 2n slots to an independent-digit calculation."""
    h = .45
    a = .14/(1+np.arange(len(ms)))
    base = [2*m for m in ms]
    place = [prod(base[:i]) for i in range(len(ms))]
    n = prod(base)
    slots = np.arange(2*n)
    levels = np.full(2*n,h)
    qs, digits, blocks = [], [], []
    for m, step, amp in zip(ms,place,a):
        z = np.arange(m)
        q = np.exp(1j*np.pi*((z*z)%(2*m))/m)
        qs.append(q)
        assert q.real.var() >= 1/3
        d = (slots//step)%(2*m)
        digits.append(d[:n])
        levels += amp*(1+q[d//2].real)
        # Columns of U are indexed by the candidate digit j.
        u = q[(d[:n,None]//2+z)%m]-q.mean()
        u[d[:n]%2==1,:] = 0
        blocks.append(u*sqrt(2/n))
    np.testing.assert_array_equal(levels[:n],levels[n:])
    # The exact frame Gram matrix has blocks I - 11*/m and zero cross blocks.
    for i, u in enumerate(blocks):
        for j in range(i+1):
            expected = np.eye(ms[i])-1/ms[i] if i==j else 0
            np.testing.assert_allclose(u.conj().T @ blocks[j],expected,
                                       atol=2e-12, rtol=0)
    # Reference covariance by averaging each of the other digits independently.
    reference = []
    for ell, q in enumerate(qs):
        other = np.array([0.])
        for k, qk in enumerate(qs):
            if k != ell:
                other = (other[:,None]+a[k]*(1+qk.real)).ravel()
        c = q.real
        y = np.exp(-h-other[:,None]-a[ell]*(1+c)).mean(axis=0)
        target = ((c-c.mean()) @ y)/len(c)/sqrt(2)
        assert -target >= exp(-h-2*a.sum())*a[ell]*c.var()/sqrt(2)-1e-13
        reference.append(target)
    tests = [tuple(0 for _ in ms), tuple(m-1 for m in ms),
             tuple(m//3 for m in ms), tuple((3+7*k)%m for k,m in enumerate(ms))]
    carried = 0
    for js in tests:
        offset = sum(2*j*step for j,step in zip(js,place))
        assert 0 <= offset < n
        response = np.exp(-levels[offset:offset+n])/sqrt(n)
        for ell,(m,j,step,d,u) in enumerate(zip(ms,js,place,digits,blocks)):
            shifted = ((slots[:n]+offset)//step)%(2*m)
            carry = (shifted-d-2*j)%(2*m)
            assert np.all(carry <= 1)
            carried += int(carry.sum())
            keep = d%2==0
            # A one-unit carry cannot move an even digit into another pair.
            np.testing.assert_array_equal(shifted[keep]//2,(d[keep]//2+j)%m)
            actual = np.vdot(u[:,j],response).real
            assert abs(actual-reference[ell]) < 2e-13
    assert carried > 0
    print("Radices %s n=%d offsets=%d carries=%d min |Re amplitude| %.9f" %
          (base,n,len(tests),carried,min(abs(x) for x in reference)))


if __name__ == '__main__':
    walsh()
    multiscale([64,64])
    multiscale([4,8,16])
