"""D1–D8 独立复算。运行 python cavity.py。依赖 NumPy、SciPy，不读写其他文件。"""
from collections import Counter, defaultdict
from decimal import Decimal, localcontext
from fractions import Fraction
from math import comb, factorial, gcd, isqrt, log, pi, sqrt
import numpy as np
from scipy.optimize import brentq, linprog
from scipy.special import zeta


def modes(radius):
    # 单光子能量平方、指标是否互素、偏振数。去掉 2 个或更多零。
    for x in range(radius + 1):
        for y in range(isqrt(radius**2 - x*x) + 1):
            for z in range(isqrt(radius**2 - x*x - y*y) + 1):
                zeros = (x == 0) + (y == 0) + (z == 0)
                if zeros <= 1:
                    yield x*x + y*y + z*z, gcd(x, y, z) == 1, 2 - zeros


def root(n):
    # sqrt(n) = k sqrt(s)，s 无平方因子。
    k = 1
    d = 2
    while d*d <= n:
        while n % (d*d) == 0:
            k *= d
            n //= d*d
        d += 1
    return k, n


def cube(E):
    # 用平方根系数向量作精确键，格外避免把相近浮点数误作同一能量。
    mult = Counter()
    for n, _, pol in modes(E):
        mult[n] += pol
    scale = 10**32
    levels = defaultdict(int)

    def visit(start, occ, lower, upper, count):
        assert upper <= E*scale  # 每个入选能量由整数上下界认证
        levels[tuple(sorted(occ.items()))] += count
        for i in range(start, len(terms)):
            lo, hi, k, s, multiplicity = terms[i]
            if lower + lo > E*scale:
                break
            for j in range(1, (E*scale-lower)//lo + 1):
                state = occ.copy()
                state[s] = state.get(s, 0) + j*k
                visit(i+1, state, lower + j*lo, upper + j*hi,
                      count * comb(multiplicity+j-1, j))

    terms = []
    for n, mult_n in sorted(mult.items()):
        v = isqrt(n * scale**2)
        terms.append((v, v + (v*v != n*scale**2), *root(n), mult_n))
    visit(0, {}, 0, 0, 1)
    spec = np.array(sorted(sum(c*sqrt(s) for s, c in t) for t in levels))
    assert len(spec) == 1 or np.min(np.diff(spec)) > 1e-12
    return sum(levels.values()), spec, levels.keys()


def certify_eight(levels):
    """用整数和有理数证明 Δ=15550/127 的最大圆隙小于 1/160。"""
    def angle(a):
        # 交错的 arctan(1/a) 级数，偶数项和为下界。
        low = sum(Fraction((-1)**k, (2*k+1)*a**(2*k+1)) for k in range(32))
        return low, low+Fraction(1, 65*a**65)
    scale = 10**32
    l5, h5 = angle(5)
    l239, h239 = angle(239)
    # Machin 公式给出 127 * 2π，所有角度均按 127 * scale 放大。
    turn_low = int(127*scale*(32*l5-8*h239))
    turn_high = int(127*scale*(32*h5-8*l239))+1
    arcs = []
    for terms in levels:
        lo = hi = 0
        for s, c in terms:
            v = isqrt(s*scale**2)
            lo += c*v
            hi += c*(v+1)
        k = (15550*lo)//turn_high
        if (15550*hi)//turn_low == k:
            arcs.append((15550*lo-k*turn_high, 15550*hi-k*turn_low))
    arcs.sort()
    assert arcs[0] == (0, 0)
    arcs.append((turn_low, turn_high))
    assert all(b <= c for (_, b), (c, _) in zip(arcs, arcs[1:]))
    upper = max(d-a for (a, _), (_, d) in zip(arcs, arcs[1:]))
    assert 160*upper < 127*scale
    print("8 dates, exact gap certificate, upper bound rounded", upper/(127*scale))


def log_constant(A, d):
    return (d+1) * (A*factorial(d)*zeta(d+1)/d**d)**(1/(d+1))


def mode_test():
    for R in (20, 50, 100):
        total = primitive = 0
        seen = set()
        for n, prim, pol in modes(R):
            total += pol
            primitive += prim
            seen.add(n)
        sq = {s for s in range(2, R*R+1) if root(s)[0] == 1}
        assert (sq & seen) == {s for s in sq if s % 8 != 7}
        print("R, modes/R^3, primitive/R^3, radicals/R^2",
              R, total/R**3, primitive/R**3, len(sq & seen)/R**2)
    print("density limits", pi/3, pi/(6*zeta(3)), 5/pi**2)
    state = log_constant(pi/3, 3)
    generic = log_constant(pi/(6*zeta(3)), 3)
    cube_c = log_constant(5/pi**2, 2)
    assert abs(generic/state - (2*zeta(3))**(-0.25)) < 1e-14
    print("log constants and ratio", state, generic, cube_c, generic/state)


def packing(spec, T):
    picked = []
    for x in spec:
        if not picked or x-picked[-1] >= 1/T:
            picked.append(x)
    return np.array(picked)


def readout(spec, T=100., N=14):
    levels = packing(spec, T)
    assert levels.size >= N
    best = 0.
    for dt in np.linspace(T/(2*N), T/N, 53):
        t = dt*np.arange(N)
        V = np.exp(-1j*np.outer(levels, t))/sqrt(levels.size)
        vals, U = np.linalg.eigh(V.conj().T @ V)
        Ghalf = (U*np.sqrt(np.maximum(0., vals))) @ U.conj().T
        worst = np.min(abs(Ghalf.diagonal())**2)
        f = np.mean(np.exp(-1j*np.outer(levels, dt*np.arange(1, 2*N))), axis=0)
        row_bound = 2 * np.sum(abs(f[:N-1])**2)
        fejer_bound = 4 * np.sum(abs(f)**2*(1-np.arange(1, 2*N)/(2*N)))
        assert 1-worst <= row_bound + 1e-11 <= fejer_bound + 2e-11
        best = max(best, worst)
    print("pack size, N, best tested worst success", levels.size, N, best)


def zero_error(spec, N=8):
    # 只用实际光腔能量，搜到合适的步长后，在该点集上解非负三角矩。
    gap, dt = min((np.diff(np.sort((spec*t) % (2*pi)), append=2*pi).max(), t)
                  for t in np.linspace(10., 130., 128))
    assert gap < 1/(20*N)
    theta = (spec*dt) % (2*pi)
    Z = np.exp(1j*np.outer(np.arange(1, N), theta))
    A = np.vstack([np.ones(len(spec)), Z.real, Z.imag])
    y = np.zeros(2*N-1)
    y[0] = 1.
    result = linprog(np.zeros(len(spec)), A_eq=A, b_eq=y, bounds=(0, None),
                     method="highs")
    assert result.success
    weights = np.maximum(0., result.x)
    V = np.sqrt(weights[:, None])*np.exp(-1j*np.outer(theta, np.arange(N)))
    err = np.max(np.abs(V.conj().T @ V - np.eye(N)))
    assert err < 1.e-7
    print("moment test N, step, gap, sufficient-gap threshold, Gram error",
          N, dt, gap, 1/(20*N), err)


def scale_test():
    # 对照 D6 的低能基线+整数梯子+逐级差分，用较高精度处理相减消去。
    with localcontext() as ctx:
        ctx.prec = 100
        D = Decimal
        w = D(2).sqrt()
        R = 6
        stages = [(r, 64) for r in range(1, R+1)]
        while stages[-1][1] < 512:
            m = stages[-1][1]
            stages.append((R, min(512, m+(m+R-1)//R)))
        last, baseline, blocks = w, D(0), []
        for r, m in stages:
            pair = [D(0), D(0)]
            for j in range(2*r+1):
                pair[j%2] += comb(2*r, j)*D(m*m+(1+j)**2).sqrt()
            step = abs(pair[0]-pair[1])
            assert 0 < step < last
            copies = int(last//step)+1
            baseline += copies*min(pair)
            blocks.append((copies, step))
            last = step
        for j in range(201):
            target = baseline+w*D(j)/71
            residue = target-baseline
            residue -= (residue//w)*w
            for copies, step in blocks:
                chosen = int(residue//step)
                assert 0 <= chosen <= copies
                residue -= chosen*step
                assert 0 <= residue < step
        print("two-mode-axis scale test, baseline and final mesh",
              float(baseline), float(last))


def constants():
    for p in (.5, .75, .9, .99, 1.):
        if p == 1.:
            x = .5
        else:
            u = brentq(lambda v:v*(v+1)*np.log1p(1/v)**2-p, 1e-14, 1e4)
            x = u*(u+1)*np.log1p(1/u)-u
            z = (np.arange(50000)+.5)/50000
            w = u*(u+1)/(u+z)**2
            assert abs((w*z).mean()-x) < 1e-7
            assert abs(np.sqrt(w).mean()**2-p) < 1e-7
        print("p, x_p, N_cut/(ET), N_av/(ET)", p, x, 1/(2*pi*p), 1/(2*pi*x))


if __name__ == "__main__":
    mode_test()
    for E in (1, 2, 3, 4, 6, 8, 10, 12, 14):
        states, spectrum, levels = cube(E)
        print("E, D(E), L(E)", E, states, len(spectrum))
        if E == 2:
            assert (states, len(spectrum)) == (6, 3)
        if E == 14:
            assert (states, len(spectrum)) == (12409661, 8712)
    certify_eight(levels)
    readout(spectrum)
    zero_error(spectrum)
    scale_test()
    constants()
    print("D1-D8 numerical checks OK")
