"""Finite checks for critical estimates G1--G5.

Checks on the geometric powers use the explicit decreasing function (z+t)^(-1/3).
That is the comparison function in the proof, not simulated quantum data.
"""
from math import ceil, exp, expm1, floor, log, log1p, pi, sqrt
import numpy as np
from scipy.integrate import quad


def rates(T, B):
    m = max(1., B)
    length = 1+log(T/m)
    p = (B/length)**(1/3)
    scale = 1+length*min(p, sqrt(p))
    expected = 1+min(B**(1/3)*length**(2/3), B**(1/6)*length**(5/6))
    assert abs(expected/scale-1) <= 1e-12
    return m, length, p, scale


def path_and_cover():
    # Nonuniform windows, energy and candidate dates.
    i = np.arange(1., 1201.)
    width = .05+i**.31*(1+np.cos(i*.61)**2)
    start = np.cumsum(width)-width
    T = float(width.sum())
    cost = (pi/width)**2*1.7
    for requested in (.01, 21., 2000.):
        b = (.6+np.sin(1.73*i)**4)*width**2
        b *= requested/(b@cost)
        B = b@cost
        m, L, p, scale = rates(T, B)
        lam = np.minimum(1., b)+cost*b
        U = lam @ (m+start)**(-2/3)
        upper = m**(-2/3)+(B/pi**2)**(1/3)*log1p(T/m)**(2/3)+B*m**(-2/3)
        assert 0 < U <= upper
        def curve(x):
            return float(exp(x)*sqrt(lam @ (exp(x)+start)**(-8/3))/3)
        radius = quad(curve, log(m), log(T))[0]
        assert radius <= sqrt(L*U)
        z = np.geomspace(m, 2*T, 65)
        v = np.sqrt(lam)[None, :]*(z[:, None]+start[None, :])**(-1/3)
        u = np.sum(v*v, axis=1)
        gaps = np.sum(np.diff(v, axis=0)**2, axis=1)
        assert np.all(gaps <= -np.diff(u)+1e-13)
        print("G2 B=%.5g L=%.5g U=%.7g length=%.7g" % (B, L, U, radius))
    for alpha in (1e-5, .1, .49, .9, .99999):
        p = i**(-.37)
        q = p[::-1].copy()
        p /= p.sum()
        q /= q.sum()
        r = alpha*p+(1-alpha)*q
        info = alpha*(p@np.log(p/r))+(1-alpha)*(q@np.log(q/r))
        bound = alpha*(1-alpha)*np.sum((p-q)**2/r)
        assert 0 < info <= bound <= 2*np.sum((np.sqrt(p)-np.sqrt(q))**2)


def delta(z, zp, pos):
    return -(z+pos)**(-1/3)*np.expm1(-np.log1p((zp-z)/(z+pos))/3)


def dyadic():
    # Upper estimates on each charge and lower estimates on squared separation.
    A, D = 12., 36.
    for B in (.05, 1., 100., 1e5, 1e9):
        J = 108
        T = max(1., B)*2.**J
        m, L, p, scale = rates(T, B)
        x = m*2.**np.arange(ceil(J/3), floor(2*J/3)+1)
        w = A*x**(1/3)/p
        n = np.floor(x/(2*w))
        price = np.sum(D*n/w**2)
        assert price <= B and min(n) >= 4 and max(2*x) <= T
        measures = []
        for z in x[:13]:
            for r in [.0001, .01, .1, 1., 2., 5., 10., 14.]:
                zp = z*exp(r)
                assert zp <= x[-2]
                low = n@delta(z, zp, 2*x)**2
                high = n@delta(z, zp, x)**2
                assert 0 < low <= high
                measures.append(low/(p*min(r*r, r)))
        assert min(measures) > 1e-5
        print("G3 B=%.5g P=%.6g R=%.6g price/B=%.7g distance ratio>=%.7g" %
              (B, p, scale, price/B, min(measures)))
    constant = []
    for B in (1e6, 1e12, 1e24, 1e36):
        T = 2*B
        m, L, p, scale = rates(T, B)
        n = floor(T/(2*A))
        assert n*D/A**2 <= B
        step = B**(5/6)
        constant.append(float(n*delta(B, B+step, T)**2))
    assert min(constant) > 1e-4 and max(constant) < 2*min(constant)
    print("G4 squared geometric separation %.8f..%.8f" %
          (min(constant), max(constant)))


def pair():
    # Transform the integral in G5 twice. x=ln y and
    # v=(1/3)ln(1+(exp(r)-1)/y) give two different regular quadratures.
    ratios = []
    for r in (.001, .025, .25, .8, 1., 3., 9., 60., 125.):
        def lhs(x):
            return (-expm1(-log1p(expm1(r)*exp(-x))/3))**3
        def rhs(v):
            return 3*expm1(-v)**2/(1+exp(-v)+exp(-2*v))
        a = quad(lhs, 0, r+50., epsabs=1e-21, epsrel=2e-11)[0]
        b = quad(rhs, 0, r/3, epsabs=1e-21, epsrel=2e-11)[0]
        assert abs(a/b-1) < 1e-9
        ratios.append(a/min(r**3, r))
    assert min(ratios) > .01 and max(ratios) < 1
    print("G5 cubic integral ratios %.7g..%.7g" % (min(ratios), max(ratios)))
    A, D, z = 12., 36., 64.
    for B in (1., .2, .01, .0004):
        n = ceil(8/sqrt(B))
        p = (B/n)**(1/3)
        x0 = max(z, (8*A/p)**1.5)
        xs = x0*2.**np.arange(n)
        w = A*xs**(1/3)/p
        counts = np.floor(xs/(2*w)+1e-10)
        price = D*np.sum(counts/(w*w))
        assert min(counts) >= 4 and 0 < price <= B
        gap = n*log(2)+log(x0/z)
        total = counts @ delta(z, 2**float(n)*x0, 2*xs)**2
        assert 0 < gap*sqrt(B) < 14
        assert total > 1e-4
        print("G5 B=%.5g  r*sqrt(B)=%.7g  proxy=%.7g" %
              (B, gap*sqrt(B), total))


def stopping():
    """Check the two cost sums and the truncated exponential estimate."""
    rate = 5.
    tau = .125
    for count in (8, 16, 32, 48, 64):
        u = np.arange(count+1)
        probabilities = np.exp(-rate*u)
        probabilities[:-1] -= probabilities[1:].copy()
        assert abs(probabilities.sum()-1) < 1e-13
        budget = (1.+u)**5
        expectation = budget@probabilities
        compensated = count**4*np.expm1(tau*budget/count**4)@probabilities
        assert 1 <= expectation < 1.3 and 0 < compensated < .2
    rho = exp(-rate)/(1-exp(-rate))
    assert rho < .01
    # A delayed observation sees a geometric loss in the index slope.
    for Q in [5., 20., 100.]:
        for d in [0, 1, 2, 5]:
            scale = Q**d
            direct = (2+1/scale)**(-4/3)
            assert 3**(-4/3) <= direct < 1
            # Sum of the integer reference law used in the entropy argument.
            normaliser = 1+2/expm1(1/scale)
            assert normaliser <= 1+2*scale
    print("G6-G8 geometric comparison rho %.8f  cost %.8f  compensated %.8f" %
          (rho, expectation, compensated))


def inverse_step():
    """Finite matrix check with a shared Gaussian innovation and one random
    input difference. The conditional future effect depends on the difference.
    """
    from scipy.special import roots_hermitenorm
    x, weights = roots_hermitenorm(36)
    weights /= sqrt(2*pi)
    nu, r = .35, .025
    white = sqrt(nu)*x[:, None]
    diff = sqrt(r)*x[None, :]
    ww = np.outer(weights, weights)
    mean = lambda arr: np.einsum("ij,ijkl->kl", ww, arr)
    val = np.array([-.3, .7, 1.2])
    A = np.diag(val)
    psi = np.array([.1j, .8+.2j, -.35])
    psi /= np.linalg.norm(psi)
    matrix = np.array([[.4, .12-.1j, -.15], [.12+.1j, .62, .05j],
                       [-.15, -.05j, .8]])
    assert np.min(np.linalg.eigvalsh(matrix)) > 0
    assert np.max(np.linalg.eigvalsh(matrix)) < 1
    phase = (white+diff)[..., None]*val+diff[..., None]*np.array([.5, .2, -.2])
    u = np.exp(-1j*phase)
    effect = u[..., None, :]*matrix*u.conj()[..., :, None]
    prev = mean(effect)
    measure = lambda a: np.vdot(psi, a@psi).real
    b = measure(A@A)
    commutator = (A@prev-prev@A)
    np.testing.assert_allclose(commutator, mean(white[..., None, None]*effect)/(1j*nu),
                               atol=1e-12)
    eye = np.eye(3)
    for shift in (2., 4., 20.):
        F = np.linalg.inv(shift*eye-prev)
        C = np.linalg.inv(shift*eye-effect)
        centered = C-F
        V = measure(mean(centered@centered))
        gap = mean(C)-F
        np.testing.assert_allclose(gap, mean(centered@(shift*eye-effect)@centered),
                                   atol=1e-13)
        assert measure(gap) >= (shift-1)*V
        assert np.linalg.norm(A@F@psi) <= (sqrt(b)+shift*sqrt(V/nu))/(shift-1)
        rad = np.exp(1j*diff[..., None]*val)
        change = measure(F-mean(rad.conj()[..., :, None]*C*rad[..., None, :]))
        upper = -(shift-1)*V+2*sqrt(r*b*V)+r*sqrt(b)*np.linalg.norm(A@F@psi)
        assert change <= upper <= 30*r*b/shift
        print("G9 shift %g    V %.7g   change %.7g   upper %.7g" %
              (shift, V, change, upper))


def hybrid():
    """Test a noncommuting sequence on a recycled qubit. Use characteristic
    functions of Gaussian inputs. The covariances are synthetic."""
    times = np.arange(6)
    def cov(z):
        a = (z+times)**(-1/3)
        return np.eye(6)+np.diag(a)+.05*np.outer(a, a)*np.exp(-abs(times[:, None]-times))
    def circuit(M):
        freq = np.zeros((1, 6))
        amps = np.array([[1., 1j]])/sqrt(2)
        b = []
        for i in times:
            off = freq[:, None, :]-freq[None, :, :]
            gram = np.exp(-.5*np.einsum('ijk,kl,ijl->ij', off, M, off))
            rho = amps.T@gram@amps.conj()
            assert abs(np.trace(rho)-1) < 1e-12
            if i == 5:
                return np.array(b), rho
            row = np.array([1., np.exp(.73j*i)])/sqrt(2)
            A = np.outer(row, row.conj())
            b.append(np.trace(A@rho).real)
            amps = np.concatenate((amps@(np.eye(2)-A).T, amps@A.T))
            freq = np.concatenate((freq, freq+np.eye(6)[i]))
    m, n, last = cov(8), cov(64), cov(1000)
    proj = np.diag((times < 3).astype(float))
    mid = n+proj@(m-n)@proj
    ref = n+proj@(last-n)@proj
    for x in [m, n, mid, ref, last]:
        assert np.min(np.linalg.eigvalsh(x)) > .8
    bx, rx = circuit(m)
    by, ry = circuit(n)
    bz, rz = circuit(last)
    bi, ri = circuit(mid)
    br, rr = circuit(ref)
    np.testing.assert_allclose(br[:3], bz[:3], atol=1e-13)
    np.testing.assert_allclose(bi[:3], bx[:3], atol=1e-13)
    assert abs(br[-1]-bz[-1]) > 1e-6 and abs(bi[-1]-bx[-1]) > 1e-6
    distance = lambda x, y: np.sum(abs(np.linalg.eigvalsh(x-y)))/2
    sides = distance(rx, ri)+distance(ri, rr)+distance(rr, ry)
    assert 0 < distance(rx, ry) <= sides
    print("G10 prefix costs matched.  distance %.7g  via hybrids %.7g" %
          (distance(rx, ry), sides))


def variation():
    # Nonuniform intervals and the weight used in G11.
    t = np.geomspace(1, 1e20, 220)
    width = np.diff(t)
    end = t[1:]
    density = np.sin(end)**2
    e = 18/width**2
    for z in (2., 1e8, 1e11):
        for R in (z*2, z*1e4, z*1e8):
            mask = (end <= R)
            V = np.sum(e[mask]*density[mask]*np.minimum(1, end[mask]/z))
            D = 1+log(R/z)
            val = np.sum(density[mask]*(z+end[mask])**(-2/3))
            assert 0 < val <= V**(1/3)*(2*D)**(2/3)
    def scale(B, T):
        length = 1+log(T/max(1., B))
        if B <= length:
            return 1+B**(1/3)*length**(2/3)+B**(7/6)
        return length*B**(1/6)
    for B in (1e-4, .1, 1, 30., 1e3, 2e4):
        for T in (1e6, 1e25, 1e100):
            for j in range(20):
                b = 2**j*B
                cur = scale(b, T) if 2*b <= T else 1+T**(1/6)
                assert cur <= 4*2**(7*j/6)*scale(B, T)
    print("G11-G12 weighted prefix bounds and 360 budget comparisons passed.")


if __name__ == "__main__":
    path_and_cover()
    dyadic()
    pair()
    stopping()
    inverse_step()
    hybrid()
    variation()
