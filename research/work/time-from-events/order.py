"""B 篇有限算例。标准库即可。坐标只用于模拟观测、验证结论。
运行 python -B -W error order.py。有限图未必保留稠密集的可辨性。
"""
from itertools import product
from math import exp, hypot, isqrt, pi
from random import Random


def comparable(x, y):
    return (x[0]-y[0])**2 >= (x[1]-y[1])**2 + (x[2]-y[2])**2


def propagate(neighbors):
    """B1 只用邻居集，箭头由任意第一条边开始传递。"""
    first = min(neighbors)
    pending = [(first, min(neighbors[first]))]
    arrows = set()
    while pending:
        a, b = pending.pop()
        if (a, b) in arrows:
            continue
        assert (b, a) not in arrows
        arrows.add((a, b))
        pending.extend((a, c) for c in neighbors[a]-neighbors[b]-{b})
        pending.extend((c, b) for c in neighbors[b]-neighbors[a]-{a})
    return arrows


def finite_order():
    pts = list(product(range(4), range(3), range(3)))
    Random(18).shuffle(pts)
    graph = {i: {j for j, y in enumerate(pts) if i != j and comparable(x, y)}
             for i, x in enumerate(pts)}
    arrows = propagate(graph)
    truth = {(i, j) for i in graph for j in graph[i] if pts[i][0] < pts[j][0]}
    assert arrows == truth or arrows == {(j, i) for i, j in truth}
    # 落在同一条类时线时完全图只能传递第一条边。
    assert len(propagate({i: set(range(5))-{i} for i in range(5)})) == 1
    print("B1  unlabeled directions recovered up to reversal", len(arrows))


def antipodes():
    # B3 静态球面大圆上的经度作空间坐标，角度和时间单位均为 pi/6。
    def before(a, b):
        delta = abs(b[1] - a[1])
        return a[0] < b[0] and b[0] - a[0] >= min(delta, 12-delta)

    for duration, expected in [(6, False), (8, True)]:
        x, y = (0, 0), (duration, 6)
        middle = [p for p in product(range(duration), range(12))
                  if before(x, p) and before(p, y)]
        pairs = [(u, v) for u in middle for v in middle
                 if u != v and not before(u, v) and not before(v, u)]
        assert pairs
        branched = any(before(z, u) and before(z, v)
                       for z in middle for u, v in pairs)
        assert branched == expected
        print("B3  antipodes duration, incomparable pairs, common stem",
              duration, len(pairs)//2, branched)


def curved():
    # B4 2+1 维，g=exp(2 eta) * Minkowski。用复合辛普森公式积分体积。
    def volume(a, b):
        h = (b-a)/32
        total = 0.
        for j in range(33):
            t = a + j*h
            weight = 1 if j in (0, 32) else 4 if j % 2 else 2
            total += weight * exp(3*t) * pi * min(t-a, b-t)**2
        return h*total/3

    errors = []
    for n in (1, 4, 16, 64):
        length = sum((12*volume(j/n, (j+1)/n)/pi)**(1/3) for j in range(n))
        errors.append(abs(length - (exp(1)-1)))
    assert all(x > 10*y for x, y in zip(errors, errors[1:]))
    assert errors[-1] < 1e-5
    print("B4  errors at 1,4,16,64 subintervals", errors)


def polarity():
    """B6 六事件及其补图的传递定向，另验证两个不同的读错率。"""
    from itertools import combinations
    from math import cos, sin
    pts = [(s*.6, s*cos(2*pi*j/3), s*sin(2*pi*j/3))
           for s in (-1, 1) for j in range(3)]
    pairs = list(combinations(range(6), 2))
    edges = {(i, j) for i, j in pairs if comparable(pts[i], pts[j])}

    def count(graph):
        result = 0
        for bits in product([False, True], repeat=len(graph)):
            arrows = {e if forward else e[::-1] for e, forward in zip(graph, bits)}
            if all((x, z) in arrows for x, y in arrows for u, z in arrows if y == u):
                result += 1
        return result

    counts = count(edges), count(set(pairs)-edges)
    assert counts == (2, 0)
    # 在有限支撑的参考分布上把第三点取遍。允许同一位置的独立副本。
    alpha, beta = .11, .78
    rows = [[alpha if x != y and comparable(x, y) else beta for y in pts] for x in pts]
    for i, j in pairs:
        diff = [x-y for x, y in zip(rows[i], rows[j])]
        score = max(abs(sum(x*y for x, y in zip(diff, row))) for row in rows)/6
        d = sum(x != 0 for x in diff)/6
        assert .5*(alpha-beta)**2*d - 1e-12 <= score <= abs(alpha-beta)*d+1e-12
    print("B6  orientations of crown and complement", counts)


def noisy_table():
    """B6–B7 同一无序点对只观测一次。选邻居时不用待检验行。"""
    rng = Random(1718)
    n, p = 1024, .20

    def draw():
        while True:
            t, x, y = (rng.uniform(-1, 1) for _ in range(3))
            if abs(t) + hypot(x, y) < 1:
                return t, x, y

    def read(x, y):
        return 1 if comparable(x, y) != (rng.random() < p) else -1

    candidates = [draw() for _ in range(n)]
    refs = [draw() for _ in range(n)]
    rows = [[read(z, v) for v in refs] for z in candidates]
    anchor = (-.45, 0., 0.)
    held_out = [read(anchor, z) for z in candidates]
    for target in [(.42, 0., 0.), (-.45, .35, 0.)]:
        row = [read(target, v) for v in refs]
        scores = [sum(a*b for a, b in zip(row, r)) for r in rows]
        top = sorted(range(n), key=scores.__getitem__, reverse=True)[:isqrt(n)]
        vote = sum(held_out[i] for i in top)
        assert vote != 0 and (vote > 0) == comparable(anchor, target)
        print("B7  true edge, noisy majority score", comparable(anchor, target), vote)


if __name__ == "__main__":
    finite_order()
    antipodes()
    curved()
    polarity()
    noisy_table()
