"""B 篇可重复自检。只使用标准库。数值例不替代证明。"""
from itertools import permutations
from math import exp, fsum, inf, isclose, log, sqrt, tanh
from random import Random


def close(x, y):
    assert isclose(x, y, rel_tol=1e-11, abs_tol=1e-12), (x, y)


def race(mode, steps=100000):
    """两条交替跳链。按过去胜者更新倍率，在跳后核验 (B6)。"""
    rng = Random(20261216)
    lambdas, nus = (2.0, 5.0), (1.5, 3.0)
    visits = [[0, 0] for _ in range(4)]
    wins, elapsed, previous = 0, 0.0, False
    for k in range(steps):
        i, j = wins % 2, (k - wins) % 2
        la, nu = lambdas[i], nus[j]
        common = 1.0 if mode == "plain" else (3.0 if previous else 0.5)
        diff = {"plain": 0, "common": 0, "shift": 0.3,
                "feedback": (0.3 if previous else -0.3)}[mode]
        rate_a, rate_b = common * la * exp(diff), common * nu
        elapsed += rng.expovariate(rate_a + rate_b)
        previous = rng.random() < rate_a / (rate_a + rate_b)
        wins += int(previous)
        row = visits[2 * i + j]
        row[int(previous)] += 1
        n = sum(row)
        width = sqrt(log(8 * n * (n + 1) / 0.05) / (2 * n))
        bias = 0.3 if mode == "feedback" else 0
        x = log(la / nu) + (0 if bias else diff)
        assert row[1] / n + width >= 1 / (1 + exp(-x + bias))
        assert row[1] / n - width <= 1 / (1 + exp(-x - bias))
    return wins / (steps - wins), elapsed, visits


def distances(size, arcs):
    """差分约束闭包。负环例只看对角线符号。"""
    d = [[0 if u == v else inf for v in range(size)] for u in range(size)]
    for u, v, w in arcs:
        d[u][v] = min(d[u][v], w)
    for k in range(size):
        for i in range(size):
            for j in range(size):
                d[i][j] = min(d[i][j], d[i][k] + d[k][j])
    return d


def check_history():
    ratio = (1 / 1.5 + 1 / 3) / (1 / 2 + 1 / 5)
    base, common, shift, feedback = map(race, ("plain", "common", "shift", "feedback"))
    assert base[2] == common[2] and not isclose(base[1], common[1], rel_tol=0.01)
    assert abs(base[0] / ratio - 1) < 0.025
    assert abs(shift[0] / (exp(0.3) * ratio) - 1) < 0.025
    assert exp(-0.3) < feedback[0] / ratio < exp(0.3)
    print("B1 B2 B5  R, plain, common, shift, feedback:",
          *(round(x, 6) for x in [ratio, base[0], common[0], shift[0], feedback[0]]))


def check_graph():
    y, r = log(2), log(1.1 / 0.9)
    d = distances(2, [(1, 0, y + r), (0, 1, -y + r)])
    lo, hi = exp(-d[0][1]), exp(d[1][0])
    close(lo, 18 / 11)
    close(hi, 22 / 9)
    estimate = 2 * lo * hi / (lo + hi)
    close(estimate / lo - 1, 1 - estimate / hi)
    close(estimate / lo - 1, 20 / 101)
    print("B3  ratio interval, minimax relative error:", lo, hi, estimate / lo - 1)
    arcs = [(i, (i + 1) % 4, 1) for i in range(4)]
    arcs += [((i + 1) % 4, i, 0.4) for i in range(4)]
    d = distances(4, arcs)
    pair = max((d[i][j] + d[j][i]) / 2 for i, j in permutations(range(4), 2))
    joint = max(sum(d[c[k - 1]][c[k]] for k in range(m)) / m
                for m in range(2, 5) for c in permutations(range(4), m))
    close(pair, 0.8)
    close(joint, 1)
    bad = distances(4, arcs + [(0, 1, -0.45)])
    assert any(bad[i][i] < 0 for i in range(4))
    print("B4  pair, joint:", pair, joint)
    for n in (3, 6, 9):
        arcs = [(i, j, 2 * ((j - i) % n) / n)
                for i in range(2 * n) for j in range(2 * n) if i // n != j // n]
        d = distances(2 * n, arcs)
        for i in range(2 * n):
            for j in range(2 * n):
                close(d[i][j], 2 * ((j - i) % n) / n)
        radius = fsum(d[i][(i - 1) % n] for i in range(n)) / n
        close(radius, 2 * (1 - 1 / n))
        print(f"B4  n={n} joint radius:", radius)


def check_weak():
    # alpha=2, beta=C=1. z 为两个相反模型的报告概率差。
    for n in (64, 4096, 262144, 16777216):
        u = 0.7 * n ** (-1 / 3)

        def kl(g):
            z = g * tanh(max(0, u - g * g) / 2)
            return z * log((1 + z) / (1 - z))

        close(kl(1), 0)
        worst = n * max(kl(sqrt(u) * j / 1000) for j in range(2001))
        assert 0.025 < worst <= 2 * 0.7 ** 3 / 27 + 1e-12
        print(f"B7  n={n} max-grid n*KL:", worst)
    for gamma in (0.25, 0.5, 0.75):
        def evidence(n, eta=0.5):
            return fsum(k ** (-2 * gamma) for k in range(1, n + 1) if k ** -gamma <= eta)

        early, late = evidence(1000), evidence(100000)
        if gamma == 0.5:
            assert abs(late - early - log(100)) < 0.001
        elif gamma < 0.5:
            assert late > 10 * early
        else:
            assert 0 < late - early < 2 / sqrt(1000)
        print(f"B8  gamma={gamma} weak evidence:", early, late)

    # (B10) 用三种测量强度和一个独立的随机样本检查加权估计。
    rng = Random(20261217)
    gs = [0.12] * 20000 + [0.25] * 5000 + [1.0] * 10000
    groups = [(g, gs.count(g)) for g in sorted(set(gs))]

    def score(u):
        return fsum(n * g**2 * max(0, u - g**2)**2 for g, n in groups)

    left, right = 0.0, 2.0
    for _ in range(60):
        mid = (left + right) / 2
        if score(mid) < 1:
            left = mid
        else:
            right = mid
    close(score(right), 1)
    assert score(right / 2) <= 0.25 and score(4 * right) >= 16
    x, u = 0.4, 4 * right
    num, weight, expected = 0.0, 0.0, 0.0
    for g in gs:
        h = max(0, u - g**2)
        prob = 1 / (1 + exp(-x - g**2))
        y = rng.random() < 0.5 + g * (prob - 0.5)
        num += g * h * (y - 0.5)
        weight += g**2 * h
        expected += g**2 * h * prob
    m = exp(2) / (1 + exp(2))**2
    assert expected / weight - 1 / (1 + exp(-x + u)) >= m * score(u) / weight
    assert 1 / (1 + exp(-x - u)) - expected / weight >= m * score(u) / weight
    estimate = 0.5 + num / weight
    estimate = log(estimate / (1 - estimate))
    assert abs(estimate - x) < u
    print("B8 (B10) u_N, x, estimated x:", right, x, estimate)


def check_units():
    la, nu, k = 2.5, 1.7, 0.6
    x, d = log(la / nu), 0.7
    close(((x + d) + (x - d)) / 2, x)
    g1, g2 = 0.2, 0.5
    u1, u2 = g1 ** 2, g2 ** 2
    y1, y2 = x + d * u1, x + d * u2
    close((u2 * y1 - u1 * y2) / (u2 - u1), x)
    o0, o1 = la / nu, (la + k) / nu
    recovered = k / (o1 - o0)
    close(recovered, nu)
    close(recovered * o0, la)
    print("B6 B9  recovered rates:", recovered * o0, recovered)


def boundary(r, pair):
    """逐步传播未吸收概率。位置乘二，允许半整数初态，k=3。"""
    live = {-1: 0.5, 1: 0.5} if pair else {0: 1.0}
    error, steps = 0.0, 0.0
    for _ in range(2000):
        if sum(live.values()) < 1e-17:
            break
        steps += sum(live.values())
        later = {}
        for pos, mass in live.items():
            for dest, flow in ((pos + 2, mass * r), (pos - 2, mass * (1 - r))):
                stop = 0.0
                if abs(dest) >= (7 if pair else 8):
                    stop = 1.0
                elif not pair and abs(dest) == 6:
                    stop = 0.7
                if dest < 0:
                    error += flow * stop
                if stop < 1:
                    later[dest] = later.get(dest, 0) + flow * (1 - stop)
        live = later
    assert sum(live.values()) < 1e-17
    return error, steps


def check_finite_reader():
    for u in (0.1, 0.01, 0.001):
        # alpha=2, beta=C=1。网格验证最坏两种模型可以由一个固定源翻转得到。
        contrast = [g * tanh(max(0, u - g*g)/2)
                    for g in (sqrt(u) * i / 1000 for i in range(1301))]
        best = max(contrast)
        assert abs(best * (3 * sqrt(3)) / u**1.5 - 1) < 0.001
        for signal in contrast:
            flip = (1 - signal / best) / 2
            for sign in (-1, 1):
                p = (1 + sign * best) / 2
                close(p * (1 - flip) + (1 - p) * flip, (1 + sign * signal) / 2)
    # 用 F3 的数值作为校准后的 p_*，核验后续任意更好读数时的装置曲线。
    for pair in (False, True):
        last_error, last_time = 1, inf
        for r in (2 / 3, 0.7, 0.75, 0.8, 0.9, 0.95):
            error, steps = boundary(r, pair)
            assert error < last_error and steps < last_time
            last_error, last_time = error, steps
            z = r / (1 - r)
            v = log(z) / 2
            if pair:
                close(error, (z**4 + z**3 - 2) / (2 * (z**7 - 1)))
                close(steps, 7 / (tanh(v)/tanh(3*v) + tanh(v)/tanh(4*v)))
            else:
                outward = (r * z**3 + 1 - r) / (1 + z**3)
                w = 0.3 * outward / (0.7 + 0.3 * outward)
                close(error, (1 - w)/(1 + z**3) + w/(1 + z**4))
                if r == 2 / 3:
                    close(error, 0.1)
                    close(steps, 621 / 80)
        print("B10  paired states, error and time at r=0.95:", pair, last_error, last_time)


if __name__ == "__main__":
    check_history()
    check_graph()
    check_weak()
    check_units()
    check_finite_reader()
