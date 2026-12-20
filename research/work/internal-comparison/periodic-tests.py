"""E6 有限圆、反射补边、准备格和 (D1) 全断点自检。只用标准库。"""
from math import ceil, floor, fsum, isclose


def kernel(z, y):
    if y <= -1 or y >= 1:
        return 0.0
    return min(z * z**y - 1, z - z**y) / (1 + z)


def periodic_min(z, length, circle):
    """一周期上卷积是 z**x 的分段仿射函数，只需检验断点。"""
    knots = {0.0, length}
    points = []
    for v, w in circle:
        assert 0 <= v < length
        for shift in (-1, 0, 1):
            points.append((v + shift * length, w))
            knots.add((v + shift) % length)
    return min(fsum(w * kernel(z, x - v) for v, w in points) for x in knots)


def circle_equal(z, length, k):
    assert length / 2 < k <= length
    step = length / k
    mass = 1 / kernel(z, 1 - step)
    circle = [(j * step, mass) for j in range(k)]
    assert isclose(periodic_min(z, length, circle), 1, abs_tol=1e-10)
    if k == length:
        assert isclose(mass, (z + 1) / (z - 1), abs_tol=1e-11)
    return circle


def extend(length, circle, lo, hi):
    """保留每个圆在 [lo-1, hi+1] 的全部周期副本。"""
    return [(x, w) for v, w in circle
            for k in range(floor((lo - 1) / length) - 1, ceil((hi + 1) / length) + 1)
            if lo - 1 - 1e-12 <= (x := v + k * length) <= hi + 1 + 1e-12]


def check(z, length, target, pieces):
    p, q = z / (1 + z), 1 / (1 + z)
    s, e = z**target / (1 + z**target), 1 / (1 + z**target)
    first = []
    for left, right, circle in pieces:
        first.extend(extend(length, circle, left, right))
    # 一份原子生成一对镜像，不合并同位置。最后单列准备格。
    states = [(v, w, w * z**(-v), 0) for v, w in first]
    states += [(-v, b, a, 0) for v, a, b, _ in states]
    states.append((0, 1, 1, 1))
    assert isclose(fsum(a for _, a, _, _ in states), fsum(b for _, _, b, _ in states))
    knots = {-target, target, 0.0}
    for v, a, b, init in states:
        assert min(a, b) >= init
        assert isclose(a / b, z**v)
        knots.update((v - 1, v, v + 1))
    for x in knots:
        if 0 <= x <= target:
            assert fsum(a * kernel(z, x - v) for v, a in first) >= 1 - 2e-10
        if abs(x) <= target:
            actual = fsum(a * kernel(z, x - v) for v, a, _, _ in states)
            assert actual >= min(1, z**x) - 2e-10
    # 直接比较 (D1)，保留两列以及扣除初始质量的步骤。
    for t in [0.0] + [z**x for x in knots]:
        cost = fsum(max(0, p*a - t*q*b) + max(0, q*a - t*p*b)
                    - max(0, a - init - t*(b - init)) for _, a, b, init in states)
        reports = max(0, s - t*e) + max(0, e - t*s)
        assert cost >= reports - 2e-10, (z, length, target, t, cost, reports)
    # 下界方向。取窗口并把两端一起折回，位置重合也保留各自质量。
    for x in (2.0, 2.39, target - length):
        raw = [(v, a) for v, a, _, _ in states if x - 1 <= v < x + length + 1]
        folded = [((v - x) % length, a) for v, a in raw]
        assert isclose(fsum(w for _, w in raw), fsum(w for _, w in folded))
        assert periodic_min(z, length, folded) >= 1 - 2e-10
    return len(knots) + 1


def main():
    count, tested = 0, 0
    for z in (1.5, 2.0, 2.5):
        for length in (5, 7, 12):
            target = 20.4
            for k in range(length // 2 + 1, length + 1):
                circle = circle_equal(z, length, k)
                tested += check(z, length, target, [(0, target, circle)])
                count += 1
            # 两段拼接，含比一个周期短的段及非整接缝。
            for split in (0.32, 8.61, target - 0.58):
                left = circle_equal(z, length, length // 2 + 1)
                right = circle_equal(z, length, length)
                tested += check(z, length, target, [(0, split, left), (split, target, right)])
                count += 1
    print(f"E6: {count} constructions, {tested} D1 tests, {3*count} folded windows passed.")


if __name__ == "__main__":
    main()
