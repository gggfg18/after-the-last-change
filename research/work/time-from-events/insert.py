"""I1–I4 有限复核。纯标准库，概率及线性代数均用精确分数。
运行 python -B -W error insert.py。b=0 表示归一化，b=1 表示读灯。
查询数按不同的 (准备, 串, 读出) 计，连归一化项也计入。展示上界算法，无意压低常数。
"""
from collections import deque
from fractions import Fraction as Q
from itertools import product
from math import comb

ALPHABET = "sx"


def words(limit):
    for n in range(limit+1):
        for chars in product(ALPHABET, repeat=n):
            yield "".join(chars)


def dot(row, col):
    return sum(x*y for x, y in zip(row, col))


def step(row, matrix):
    return tuple(dot(row, col) for col in zip(*matrix))


def eye(n):
    return tuple(tuple(Q(i == j) for j in range(n)) for i in range(n))


def coefficients(H, y):
    """解 c H = y，若基子阵奇异则异常。"""
    rows = [list(col)+[value] for col, value in zip(zip(*H), y)]
    for j in range(len(H)):
        k = next(i for i in range(j, len(H)) if rows[i][j])
        rows[k], rows[j] = rows[j], rows[k]
        rows[j] = [x/rows[j][j] for x in rows[j]]
        for i in range(len(H)):
            if i != j and rows[i][j]:
                rows[i] = [x-rows[i][j]*z for x, z in zip(rows[i], rows[j])]
    return tuple(row[-1] for row in rows)


def learn(ask, starts, bound):
    """I3。这里没有真实转移矩阵，只有概率接口和秩上限。"""
    cache = {}
    P, V = [(0, "")], [("", 0)]
    initial = [(i, "") for i in range(starts)]

    def entry(row, col):
        a, u = row
        v, b = col
        key = a, u+v, b
        if key not in cache:
            cache[key] = Q(ask(*key))
            assert 0 <= cache[key] <= 1
        return cache[key]

    while True:
        assert len(P) <= bound
        H = [[entry(row, col) for col in V] for row in P]

        def fit(row):
            return coefficients(H, [entry(row, col) for col in V])

        base = list(dict.fromkeys(V+[("", 0), ("", 1)]))
        columns = [(z+v, b) for z in words(bound-len(P)) for v, b in base]
        for row in initial + [(a, u+c) for a, u in P for c in ALPHABET]:
            weights = fit(row)
            bad = next((col for col in columns
                        if entry(row, col) != dot(weights, [entry(p, col) for p in P])), None)
            if bad is not None:
                P.append(row)
                V.append(bad)
                break
        else:
            start = [fit(row) for row in initial]
            matrices = {c: tuple(fit((a, u+c)) for a, u in P) for c in ALPHABET}
            effects = [tuple(entry(row, ("", b)) for row in P) for b in (0, 1)]
            return (start, matrices, effects), cache


def verify_all_words(model, learned):
    """独立验算。用两个模型的直和做可达子空间消元，覆盖任意长输入。"""
    A, M, B = model
    C, N, D = learned
    queue = deque(a+c for a, c in zip(A, C))
    pivots = {}
    while queue:
        row = queue.popleft()
        for i, vec in pivots.items():
            row = tuple(x-row[i]*z for x, z in zip(row, vec))
        if not any(row):
            continue
        i = next(j for j, x in enumerate(row) if x)
        pivots[i] = tuple(x/row[i] for x in row)
        left, right = row[:len(B[0])], row[len(B[0]):]
        for b in (0, 1):
            assert dot(left, B[b]) == dot(right, D[b])
        for c in ALPHABET:
            queue.append(step(left, M[c])+step(right, N[c]))


def check(model, bound, rank, invisible):
    starts, M, B = model

    def ask(a, w, b):
        row = starts[a]
        for c in w:
            row = step(row, M[c])
        return dot(row, B[b])

    learned, cache = learn(ask, len(starts), bound)
    verify_all_words(model, learned)
    assert len(learned[2][0]) == rank
    assert {c for c in ALPHABET if learned[1][c] == eye(rank)} == set(invisible)
    return cache


def machine(starts, maps, lamp):
    basis = eye(len(lamp))
    matrices = {c: tuple(basis[j] for j in js) for c, js in maps.items()}
    return ([basis[i] for i in starts], matrices, [(Q(1),)*len(lamp), tuple(map(Q, lamp))])


def sharp():
    # I1–2 在带插入标记的乘积图上广度优先搜索，不预设最短长度。
    for r in range(2, 13):
        s = [(i+1) % r for i in range(r)]
        x = list(range(r-1))+[0]
        todo = deque([((0, 0, False), "")])
        seen = set()
        while todo:
            (i, j, marked), w = todo.popleft()
            if marked and ((i == r-2) != (j == r-2)):
                break
            if (i, j, marked) in seen:
                continue
            seen.add((i, j, marked))
            for c, op in (("s", s), ("x", x)):
                todo.append(((op[i], op[j], marked), w+c))
            if not marked:
                todo.append(((x[i], j, True), w+"X"))
        else:
            raise AssertionError("Missing insertion witness")
        assert w == "s"*(r-1)+"X"+"s"*(r-2)
        orbit = [0]
        while s[orbit[-1]] not in orbit:
            orbit.append(s[orbit[-1]])
        assert orbit.index(r-1) == r-1
        for goal in (r-2, r-1):
            H = [[Q(orbit[(i+j) % r] == goal) for i in orbit] for j in orbit]
            assert all(sum(row) == 1 for row in H)
            assert all(sum(col) == 1 for col in zip(*H))
        if r <= 5:
            check(machine([0], {"s": s, "x": x}, [i == r-2 for i in range(r)]), r, r, "")
    print("I1 I2  r=2..12  shortest insertion=2r-2  shortest change=r-1")


def hidden():
    # 前缀自动机和全暗分支。核对每份记录直到首次不同的答复为止。
    for L in range(5):
        r = L+2
        dark = check(machine([0], {"s": [0], "x": [0]}, [0]), r, 1, "sx")
        shortlist = [key for key in dark if key[2] == 1 and len(key[1]) == L]
        assert len(shortlist) == 2**L
        costs, first_hits = [], set()
        for letters in product(ALPHABET, repeat=L):
            w = "".join(letters)
            maps = {c: [i+1 if t == c else L+1 for i, t in enumerate(w)]+[L+1]*2
                    for c in ALPHABET}
            cache = check(machine([0], maps, [0]*L+[1, 0]), r, r, "")
            costs.append(len(cache))
            for old, new in zip(dark, cache):
                assert old == new
                if dark[old] != cache[new]:
                    assert new == (0, w, 1)
                    first_hits.add(new)
                    break
            else:
                raise AssertionError("Undetected word")
        assert len(first_hits) == 2**L
        print(f"I3  r={r}  distinct required words={len(first_hits)}  "
              f"dark queries={len(dark)}  active queries={min(costs)}..{max(costs)}")


def partial():
    # x 改变隐藏位，s 以 1/3 概率点亮可见位。最小预测秩严格小于物理状态数。
    model = machine([0, 2], {"s": range(4), "x": [1, 0, 3, 2]}, [0, 0, 1, 1])
    I = eye(4)
    S = tuple(tuple((2*u+v)/3 for u, v in zip(I[i], I[i | 2])) for i in range(4))
    assert model[1]["x"] != I and model[1]["s"] == I
    check(model, 4, 2, "sx")  # 两个准备的空串值不同，但所有操作都不可见。
    model[1]["s"] = S
    first = check(model, 4, 2, "x")
    model[1]["x"] = (I[0], I[1], I[0], I[1])
    second = check(model, 4, 2, "")
    print("I3  4 states, rank=2  invisible x / visible reset queries", len(first), len(second))


def samples():
    # I4 重复一次 x 的二项分布总变差；慢跃迁后只插入一次重置。
    n = 20
    distances = []
    for j in (3, 4, 5, 6):
        eta = Q(1, 2**j)
        p = Q(1, 2)+eta
        tv = sum(comb(n, k)*abs(p**k*(1-p)**(n-k)-Q(1, 2**n)) for k in range(n+1))/2
        assert tv**2 <= 2*n*eta**2
        distances.append(float(tv))
    assert all(a > b for a, b in zip(distances, distances[1:]))
    eps = Q(1, 500)
    I = eye(2)
    s = ((1-eps, eps), I[1])
    reset = (I[0], I[0])
    row = I[0]
    for n in range(2501):
        gap = row[1]-step(row, reset)[1]
        if n <= 5:
            assert 0 <= gap <= 5*eps
        row = step(row, s)
    assert gap > Q(99, 100)
    print("I4  TV at 20 trials", [round(t, 6) for t in distances],
          "single reset gap after 2500 steps", round(float(gap), 6))


if __name__ == "__main__":
    sharp()
    partial()
    hidden()
    samples()
