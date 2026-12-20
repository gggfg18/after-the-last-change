"""J1, J4, J6 and J7 numerical examples. Requires NumPy and SciPy.

Run with python -B -W error tracecheck.py. No files are written.
Finite examples and one seeded trajectory do not replace the proofs.
"""

from math import exp, log, log1p, fsum, pi, prod, sqrt
from decimal import Decimal, localcontext
import numpy as np
from scipy.linalg import expm, logm


STAR = 2*pi*sqrt(3)
CYCLE = np.roll(np.eye(3), 1, axis=1)


def close(a, b, tol=1e-11):
    np.testing.assert_allclose(a, b, atol=tol, rtol=tol)


def jumps():
    mu = np.ones(3)/3
    close(mu @ CYCLE, mu)
    for rates in (np.array([.2,.3,.5]), np.array([.1,.4,.5])):
        q = rates[:,None]*(CYCLE-np.eye(3))
        close(-np.trace(q), 1.)
        close(np.eye(3)+q/rates[:,None], CYCLE)
        # Independently solve the stationary equations, then recover exits.
        equations = q.T.copy()
        equations[-1] = 1.
        mass = np.linalg.solve(equations, [0.,0.,1.])
        close(mass @ q, np.zeros(3))
        close(mass, (mu/rates)/(mu/rates).sum())
        inferred = mu/mass
        inferred /= inferred.sum()
        close(inferred, rates)
        print("J1 occupation", mass, "recovered rates", inferred)

    counts = np.array([5.,9.,10.])
    optimal = np.sqrt(counts)/np.sqrt(counts).sum()
    expected = np.sum(counts/optimal)
    close(expected, np.sqrt(counts).sum()**2)
    # The Lagrange multiplier is the same on every component.
    close(counts/optimal**2, np.full(3,expected))
    for delta in (-.02,.02):
        assert np.sum(counts/(optimal+delta*np.array([1.,-1.,0.]))) > expected
    print(f"J1 minimum mean duration {expected:.10f}, rates", optimal)


def laplace():
    # E[exp(-s sum T_i)] for independent exponential holding times.
    # Geometric rates are indexed both from i=0 and from i=1.
    for first in (0,1):
        s = 1.
        n = 16
        partial = exp(-fsum(log1p(s*2.**(-i)) for i in range(first,first+n)))
        tail_bound = s*2.**(1-first-n)
        refined = exp(-fsum(log1p(s*2.**(-i)) for i in range(first,first+128)))
        assert 0 < partial*exp(-tail_bound) <= refined <= partial < 1
        with localcontext() as ctx:
            ctx.prec = 60
            reference = prod(Decimal(2)**i/(2**i+1) for i in range(first,first+192))
        close(refined, float(reference),1e-15)
        print(f"J4 rates 2^i from i={first}, Laplace(1) {refined:.12f}")
    for n in (8,32,128):
        value = exp(-fsum(log1p(1.) for _ in range(n)))
        close(value/2.**(-n),1.)
        print(f"J4 rate one, n={n}, Laplace(1) {value:.6g}")
    assert -128*log(2.) < -80


def mixed_pair(r, mixing):
    assert r >= 3 and 0 < mixing < 1
    block = np.zeros((r,r))
    block[:3,:3] = (CYCLE-np.eye(3))/3
    uniform = (np.ones((r,r))/r-np.eye(r))/(r-1)
    q = (1-mixing)*block+mixing*uniform
    for matrix in (q,q.T):
        close(matrix.sum(axis=1), 0.)
        close(np.trace(matrix), -1.)
        assert np.min(matrix[~np.eye(r,dtype=bool)]) > 0
    return q,q.T


def aliases():
    for r in (3,4,5,8,17):
        for ratio in (1.001,1.2,2.):
            p = ratio*STAR
            q, other = mixed_pair(r,1-STAR/p)
            assert np.linalg.norm(q-other,2) > .25
            for k in (1,2,3):
                close(expm(k*p*q),expm(k*p*other))
        if r > 3:
            gaps = []
            for mix in (1e-3,1e-4,1e-5):
                q, other = mixed_pair(r,mix)
                gap = np.linalg.norm(expm(STAR*q)-expm(STAR*other),2)
                # The uniform generator acts by -1/(r-1) on the contrast plane.
                predicted = 2*exp(-STAR*((1-mix)/2+mix/(r-1)))*np.sin(pi*mix)
                close(gap/predicted,1.,1e-7)
                assert gap > 1e-9
                gaps.append(float(gap))
            assert gaps[0] > gaps[1] > gaps[2]
            print(f"J6/J7 r={r}, critical gaps", [f"{x:.7g}" for x in gaps])


def alternating_history():
    # A single chain, no independent restarts. Use the previous endpoint as
    # the next origin. Each parity of the schedule has its own transition table.
    rng = np.random.default_rng(20261216)
    q = np.array([.2,.3,.5])[:,None]*(CYCLE-np.eye(3))
    times = np.array([1.,1.7])
    tables = np.stack([expm(t*q) for t in times])
    cdf = tables.cumsum(axis=2)
    counts = np.zeros((2,3,3),dtype=np.int64)
    state = 0
    for step, u in enumerate(rng.random(360000)):
        i = step % 2
        row = cdf[i,state]
        nxt = 0 if u < row[0] else (1 if u < row[1] else 2)
        counts[i,state,nxt] += 1
        state = nxt
    visits = counts.sum(axis=2)
    assert visits.min() > 20000
    estimated = counts/visits[:,:,None]
    error = np.max(np.abs(tables-estimated))
    sign, ld = np.linalg.slogdet(estimated)
    assert np.all(sign == 1.) and error < .012
    close(-ld, times, .035)
    # The two true times lie below STAR. Empirical principal logs need not
    # themselves be generators, so compare without treating them as exact laws.
    fitted = np.stack([logm(m)/t for m,t in zip(estimated,-ld)])
    generator_error = np.max(np.abs(fitted-q))
    assert generator_error < .03
    print(f"J7 one alternating history, max entry error {error:.6g}, "
          f"estimated lengths {-ld}, true lengths {times}, "
          f"max generator error {generator_error:.6g}")


if __name__ == "__main__":
    jumps()
    laplace()
    aliases()
    alternating_history()
