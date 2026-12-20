"""v40 E. One-copy relative phase in the closed two-field example of HL39-46.

Run python -B -W error work/internal-witness/phase_test.py
All bounds in certify() use Python integers, integer square root and Fractions.
The NumPy/SciPy calculations after that are separate finite consistency checks.
No data files, previous runs or network access are required.
"""
from collections import defaultdict
from fractions import Fraction as F
from math import factorial, isqrt

import numpy as np
from scipy.fft import dst
from scipy.linalg import expm


# All integer interval endpoints are in units of 1/S, unless noted otherwise.
S = 10**50
N = 4096
K = 2048
M = 20
A = 10**44
AMPLITUDE_DENOM = 2**24


def ceildiv(x, y):
    assert y > 0
    return -((-x)//y)


def mul(a, b):
    c = [x*y for x in a for y in b]
    return min(c)//S, ceildiv(max(c), S)


def plus(a, b):
    return a[0]+b[0], a[1]+b[1]


def neg(a):
    return -a[1], -a[0]


def sqrt_half_plus(a):
    lo, hi = a
    assert S+lo >= 0
    return isqrt((S+lo)*S//2), 1+isqrt((S+hi)*S//2)


def atan_inverse(q):
    # The alternating remainder lies between adjacent partial sums.
    z = sum(F((-1)**j, (2*j+1)*q**(2*j+1)) for j in range(40))
    return z, z+F(1, 81*q**81)


def pi_bounds():
    a, b = atan_inverse(5)
    x, y = atan_inverse(239)
    lo, hi = 16*a-4*y, 16*b-4*x
    assert 3 < lo < hi < F(22, 7)
    return lo, hi


def sine_grid():
    # Starting at pi/2, halve exactly log_2(N)-1 times.
    c = (0, 0)
    n = 2
    while n < N:
        s, c = sqrt_half_plus(neg(c)), sqrt_half_plus(c)
        n *= 2
    assert n == N
    sn, cs = (0, 0), (S, S)
    first = []
    for j in range(N//2+1):
        first.append(sn)
        sn, cs = plus(mul(sn, c), mul(cs, s)), plus(mul(cs, c), neg(mul(sn, s)))
    assert first[-1][0] <= S <= first[-1][1]
    first[-1] = (S, S)
    half = first + first[-2:0:-1]
    full = half + [neg(v) for v in half]
    assert len(full) == 2*N
    assert max(u-l for l, u in full) < 10**12
    return full


def exp_minus_inv(a):
    # a encloses -cos(v)>0. Return exp(-1/a).
    lo, hi = a
    assert 0 < lo <= hi <= S
    if hi*128 <= S:
        # e > 5/2 and (5/2)^128 > 10^50
        assert 5**128 > S*2**128
        return 0, 1
    z = S*S//(256*hi), ceildiv(S*S, 256*lo)
    assert 0 < z[0] <= z[1] < S
    # exp(-z) between terms 41 and 40 of its alternating Taylor sum.
    total = term = (S, S)
    for j in range(1, 42):
        x, y = mul(term, z)
        term = x//j, ceildiv(y, j)
        total = plus(total, neg(term) if j % 2 else term)
        if j == 40:
            upper = total[1]
    interval = total[0], upper
    assert interval[0] > 0
    for _ in range(8):
        interval = mul(interval, interval)
    return interval


def derivative_bound():
    # g/a = sin(v) exp(-y), y=-sec(v).  y'=-y^2 sin(v).
    # Even derivatives: sin(v) exp(-y) P(y). Odd: exp(-y) P(y).
    p = {0: 1}
    for j in range(M):
        d = defaultdict(int)
        for k, val in p.items():
            d[k+2] += val
            d[k+1] -= k*val
            if j % 2 == 0:
                d[k] -= val
                d[k-1] += (k-1)*val
        p = {k: val for k, val in d.items() if val}
        if j == 3:
            assert p == dict(enumerate((1, 1, 1, 6, -21, -10, 34, -12, 1)))
    elow = sum(F(1, factorial(j)) for j in range(8))
    mx = sum(abs(v)*(F(max(1,k))**k if k >= 0 else 1) / elow**max(1,k)
             for k, v in p.items())
    assert 2*F(22, 7)**2 * mx / AMPLITUDE_DENOM < A
    # Exact sine coefficients bounded by A/n^M. Each retained DST
    # coefficient also contains aliases at 2jN +/- n for j>=1.
    q = 2*N-K
    alias = F(2*A, q**M)*(1+F(q, 2*N*(M-1)))
    t2 = F(A, (M-3)*K**(M-3))
    t3 = F(A, (M-4)*K**(M-4))
    assert alias < F(1, 10**30)
    assert t2 < F(4, 10**14) and t3 < F(8, 10**11)
    return alias, t2, t3


def coefficient_boxes(alias):
    sn = sine_grid()
    supp = range(N//2+1, N)
    weights = [mul(sn[j], exp_minus_inv(sn[j-N//2])) for j in supp]
    assert all(0 <= lo <= hi <= S for lo, hi in weights)
    # Dot products of integer lower endpoints. Each true product differs
    # from such a product by <= width(weight)*S + S*maxwidth(sine).
    maxwidth = max(hi-lo for lo, hi in sn)
    error = sum(S*(hi-lo+maxwidth) for lo, hi in weights)
    w = [lo for lo, hi in weights]
    s = [lo for lo, hi in sn]
    assert max(map(abs, s)) <= S
    pl, ph = pi_bounds()
    fac = F(4, AMPLITUDE_DENOM*N*S*S)
    f1, f2 = fac*pl*pl, fac*ph*ph
    boxes = []
    for n in range(1, K+1):
        z = sum(u*s[(j*n) % (2*N)] for u, j in zip(w, supp))
        lo = S*((z-error)*(f1 if z >= error else f2) - alias)
        hi = S*((z+error)*(f2 if z >= -error else f1) + alias)
        l, h = int(lo//1), int(-((-hi)//1))
        assert 0 <= h-l <= S//10**29
        boxes.append((l,h))
    return boxes


def power_and_sum(q, k):
    # Downward-rounded q^k and 1+...+q^(k-1).
    assert 0 <= q <= S and k > 0
    if k == 1:
        return q, S
    p, g = power_and_sum(q, k//2)
    g2 = g + p*g//S
    p2 = p*p//S
    if k % 2:
        return p2*q//S, g2+p2
    return p2, g2


def certify():
    alias, tail2, tail3 = derivative_bound()
    boxes = coefficient_boxes(alias)
    lo = [0] + [max(0,l,-h) for l,h in boxes]
    hi = [0] + [max(-l,h) for l,h in boxes]
    all_modes = range(1,K+1)
    floor2, ceil2 = int(S*tail2//1), int(-((-S*tail2)//1))
    ceil3 = int(-((-S*tail3)//1))
    assert 0 <= floor2 <= ceil2
    # Unlike the sine expansion, the contribution of 2^(-n-10) is summed
    # exactly to infinity. sum_{n>=2} n^3 2^(-n-10)=51/2048.
    b_start = S//4-51*S//2048
    assert 2048*b_start == (512-51)*S
    b1lo = b_start - sum(n**3*hi[n] for n in range(2,K+1)) - ceil3
    b1hi = b_start - sum(n**3*lo[n] for n in range(2,K+1))
    assert 3*S//16 < b1lo <= b1hi < S//4
    csum3 = sum(n**3*hi[n] for n in all_modes) + ceil3
    assert csum3 < S//32
    ref = 2*(sum(n**2*hi[n] for n in all_modes)+ceil2)
    upper = all_upper = 2*ceil2
    lower, tie = 0, S
    for n in range(K, 0, -1):
        if n == 1:
            bmin, bmax = b1lo, b1hi
        else:
            bmin, bmax = lo[n]+S//(1 << (n+10)), hi[n]+ceildiv(S, 1 << (n+10))
        d_hi = ceildiv(2*S*hi[n], S+2*bmin)
        all_upper += n*n*d_hi
        if n % 2:
            upper += n*n*d_hi
            d_lo = 2*S*lo[n]//(S+2*bmax)
            q_lo = S*S//(S+2*bmax)
            p, g = power_and_sum(q_lo, n*n)
            lower += tie*d_lo*g//(S*S)
            tie = tie*p//S
    # Strict outward decimal margins, independent of formatting below.
    assert 4285*S < 10**9*lower < 10**9*upper < 4292*S
    assert 10**9*all_upper < 8909*S
    assert 10**9*ref < 8952*S
    assert boxes[0][0] > 0
    amp_lo = F(2*lo[1]*S**3, ((S+b1hi)**2-lo[1]**2)**2)
    amp_hi = F(2*hi[1]*S**3, ((S+b1lo)**2-hi[1]**2)**2)
    assert F(60,10**9) < amp_lo <= amp_hi < F(61,10**9)
    print("Certified with integer endpoints. N=%d K=%d d=%d" % (N, K, M))
    print("Alias < 1e-30, sum n^2|c| tail < 4e-14, sum n^3|c| tail < 8e-11")
    print("D(0,pi) in (4.285e-6,4.292e-6). Success in (.5000021425,.500002146)")
    print("All phase pairs D < 8.909e-6. Distance to product < 8.952e-6")
    print("First-mode signal in (6e-8,6.1e-8). These are accessible-statistic bounds.")
    return boxes, b1lo, b1hi


def finite_checks(boxes, b1lo, b1hi):
    # Independent floating point probes. They are not used to locate zeros.
    j = np.arange(1,N,dtype=float)
    v = j*(np.pi/N)
    z = np.zeros_like(v)
    support = j>N//2
    z[support] = np.sin(v[support])*np.exp(1./np.cos(v[support]))
    c = (2*np.pi**2/AMPLITUDE_DENOM/N)*dst(z,type=1)[:K]
    n = np.arange(1, K+1, dtype=float)
    mid = np.array([(x+y)/(2*S) for x,y in boxes])
    assert np.max(np.abs(c-mid)) < 4.e-22
    b = abs(mid)+np.exp2(-10.-n)
    b[0] = (b1lo+b1hi)/(2*S)
    assert abs(2*(n**3 @ b)-.5) < 1.e-9
    assert abs(mid[0]-6.774187688486979e-8) < 2.e-19
    # Check the shifted cross-covariance: choose field 1 at time t1 and
    # field 2 at t2, u=t1-t2. A shift of the state gives u -> u+phi.
    def g(r):
        return (np.sin(r)*np.exp(1./np.cos(r))/AMPLITUDE_DENOM
                if np.cos(r) < 0 else 0.)
    for angle in (.41,.97,1.6,2.2,2.74):
        for lag in (.03,2.71,3.2):
            for shift in np.linspace(0.,2*np.pi,13):
                coef = np.real(mid*np.exp(-1j*n*shift)*np.exp(-1j*n*lag))
                comp = coef @ np.sin(angle*n)/(2*np.pi**2*np.sin(angle))
                exact = (g(angle+lag+shift)+g(angle-lag-shift))/(2*np.sin(angle))
                assert abs(comp-exact) < 2.e-20
    # Individual number blocks in the first shell, with passive rotations.
    # |j, r-j> in the labelled-species basis, j photons in species 1.
    b1, c1 = b[0], mid[0]
    x, y = b1+c1, b1-c1
    X, Y = x/(1+x), y/(1+y)
    det = (1+b1)**2-c1*c1
    odd = 0.
    for r in range(17):
        t = np.arange(r+1,dtype=float)
        weights = X**t * Y**(r-t) / ((1+x)*(1+y))
        a = np.sqrt(t[1:]*t[-1:0:-1])
        # Passive real rotation taking highest j to symmetric occupation.
        R = expm(np.pi/4*(np.diag(a,1)-np.diag(a,-1)))
        state = (R*weights) @ R.T
        swap = (R*weights[::-1]) @ R.T
        maximal = .5*sum(abs(weights-weights[::-1]))
        odd += maximal
        for theta in np.linspace(0.,2*np.pi,9):
            phase = np.exp(-1j*t*theta)
            shifted = phase[:,None] * state * phase.conj()[None,:]
            assert .5*sum(abs(np.linalg.eigvalsh(shifted-state))) < maximal+1.e-14
            if abs(theta-np.pi)<1.e-15:
                assert np.max(abs(shifted-swap)) < 2.e-15
                sign_filter = (R*(weights>weights[::-1])) @ R.T
                for u in (state,shifted):
                    other = np.eye(r+1)-sign_filter
                    unselective = sign_filter@u@sign_filter + other@u@other
                    assert np.max(abs(u-unselective)) < 2.e-15
            if r == 1:
                assert abs(state[0,1]-c1/det**2) < 1.e-15
                assert abs(shifted[1,0]-np.exp(-1j*theta)*c1/det**2) < 1.e-15
                effect = np.array([[1,np.exp(1j*theta)],[np.exp(-1j*theta),1]])
                assert np.linalg.eigvalsh(effect).min() > -1.e-14
                conditional10 = effect[1,0]*state[0,1]
                assert abs(2*conditional10.real-2*c1*np.cos(theta)/det**2) < 1.e-15
    assert abs(odd-2*c1/(1+2*b1))<3.e-15
    # For the product discrimination bound, use number imbalances
    # truncated at m. Mixed input parameters here exercise the formulas
    # away from the weak physical signal.
    test_data = [(.1,.02),(.18,-.07),(.12,.08)]
    joint = np.array([1.])
    priority = 0.
    tie = 1.
    trivial = 0.
    for av, cov in test_data:
        x, y = av+abs(cov),av-abs(cov)
        X, Y = x/(1+x),y/(1+y)
        w = np.arange(-40,41,dtype=int)
        p = np.where(w>=0,X**abs(w),Y**abs(w))/(1+x+y)
        assert abs(p.sum()-1.) < 1.e-14
        d = .5*np.sum(abs(p-p[::-1]))
        assert abs(d-abs(x-y)/(1+x+y)) < 2.e-15
        priority += tie*d
        tie *= p[40]
        trivial += d
        joint = np.kron(joint,p)
    exact = .5*np.sum(abs(joint-joint[::-1]))
    assert priority <= exact+1.e-14 and exact <= trivial+1.e-14
    print("Finite checks passed: 195 shifted kernels, 17 number blocks, "
          "9 angles, product likelihoods and a conditional phase statistic.")


if __name__ == "__main__":
    finite_checks(*certify())

