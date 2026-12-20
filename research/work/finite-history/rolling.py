"""附录 B。运行 python -B -W error rolling.py，除小矩阵谱外用整数和分数。"""
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb, sqrt

import numpy as np


def strings(n):
    return ["".join(w) for w in product("01", repeat=n)]


def suffixes():
    for D in range(1, 24):
        d = D.bit_length()-1
        split = D-2**d
        words = strings(d)
        labels = words[split:] + [b+w for b in "01" for w in words[:split]]

        def context(w):
            out, = [s for s in labels if w.endswith(s)]
            return out

        trans = {(s, b): context(s+b) for s in labels for b in "01"}
        states = {"": context("0"*(d+1))}
        for n in range(1, 10):
            states = {w+b: trans[s, b] for w, s in states.items() for b in "01"}
            for k in range(1, n+1):
                hits = sum(s[-k:].zfill(k) == w[-k:] for w, s in states.items())
                assert hits == min(2**k, D)*2**(n-k)
    print("B2  suffix lengths 1..9, D=1..23, every prefix")
    for N in range(2, 8):
        short, long, blank = "0"*(N-1), "0"*N, "1"*N
        losses = []
        for n in range(1, N+1):
            hits = Q(0)
            for w in strings(n):
                state = blank
                for bit in w:
                    label = ("" if state == blank else state)+bit
                    state = short if label == long else label
                hits += (Q(2 if n == N-1 else 1, 3) if state == short else int(state == w))
            losses.append(1-hits/2**n)
        assert max(losses) == Q(1, 2**N+2**(N-1))


def windows():
    vertices = strings(2)
    phi = (1+sqrt(5))/2
    roots = []
    for A in combinations(vertices, 3):
        mat = np.array([[float(x[1:] == y[:-1]) for y in A] for x in A])
        roots.append(max(abs(np.linalg.eigvals(mat))))
    np.testing.assert_allclose(sorted(roots), [1, 1, phi, phi])
    fib = [0, 1]
    for _ in range(15):
        fib.append(sum(fib[-2:]))
    for n in range(2, 14):
        point = whole = 0
        for w in strings(n):
            state = "00"
            good = True
            for i, bit in enumerate(w):
                state = state[1]+bit
                if state == "11":
                    state = "01"
                if i:
                    good &= state == w[i-1:i+1]
            point += state == w[-2:]
            whole += good
        assert point == 3*2**(n-2) and whole == fib[n+2]
    print(f"B3  max spectral radius {max(roots):.10f}, N=10 all correct {fib[12]}/1024")


def onebit():
    # 每个前缀以真值表整数存储。新输入在最低位，逐次遍历全部 16 张表。
    # 对相同真值表去重，完全避开正文的二步递推。
    tables = {0, 1}
    for n in range(1, 6):
        M = 2**n
        new = set()
        for F in tables:
            masks = [0]*4
            for x in range(M):
                old = (F >> (x//2)) & 1
                masks[2*old + x%2] |= 1 << x
            new.update(sum(m for i, m in enumerate(masks) if g >> i & 1) for g in range(16))
        tables = new
        coords = [sum(1 << x for x in range(M) if x >> h & 1) for h in range(n)]
        best = max(sum(abs(M-2*(F ^ c).bit_count()) for c in coords) for F in tables)
        assert Q(best, M) == Q(4, 3)*(1-Q(1, 4)**((n+1)//2))
        print(f"B4  n={n} functions={len(tables)}, maximum L={Q(best,M)}")
    for n in range(1, 14):
        online = offline = 0
        for w in product((0, 1), repeat=n):
            s = 1
            for bit in w:
                s = 1-s*bit
            online += sum((s ^ (1-h%2)) == bit for h, bit in enumerate(reversed(w)))
            offline += max(sum(w), n-sum(w))
        A = Q(4, 3)*(1-Q(1, 4)**((n+1)//2))
        assert Q(online, n*2**n) == Q(1, 2) + A/(2*n)
        assert Q(offline, n*2**n) == Q(1, 2)+Q(comb(n-1, (n-1)//2), 2**n)


def random_rows():
    # 四个数依次为旧 0 输入 0、旧 0 输入 1、旧 1 输入 0、旧 1 输入 1 时写 1 的概率。
    # 用逐位置条件末态概率计算最优猜中率，不用正文的相关闭式。
    def success(rows, initial, n, i):
        end = []
        for value in (0, 1):
            p = initial
            for t in range(n):
                x = (value,) if t == i else (0, 1)
                p = sum((1-p)*rows[z] + p*rows[2+z] for z in x)/len(x)
            end.append(p)
        return (1+abs(end[1]-end[0]))/2

    for N in range(2, 13):
        rows = [Q(0), Q(2, N), Q(1), Q(1)]
        worst = min(success(rows, Q(0), n, i) for n in range(1, N+1) for i in range(n))
        assert worst == Q(1, 2)+Q(N-1, N)**(N-1)/N
    best_old = Q(0)
    fixed = {3: Q(0), 4: Q(0)}
    for rows in product([Q(i, 6) for i in range(7)], repeat=4):
        x, y, z, w = rows
        a, b = (x+y)/2, 1-(z+w)/2
        u = abs(1-a-b)
        C = 1/(1+u) if u <= Q(1, 2) else 2*(1-u)/(1+u)
        if a+b:
            old = success(rows, a/(a+b), 2, 0)
            assert old <= (1+u*C)/2
            best_old = max(best_old, old)
        for N in fixed:
            # 交换状态标签可把任一确定初态化成 0。
            fixed[N] = max(fixed[N], success(rows, Q(0), N, 0))
    assert best_old == Q(2, 3)
    for N, upper in fixed.items():
        assert upper == Q(1, 2)+Q(N-1, N)**(N-1)/N
    for k in range(21):
        u = Q(k, 20)
        a = max(Q(1, 2), u)
        b = 1+u-a
        rows = [p+sign*min(p, 1-p) for p in (a, 1-b) for sign in (-1, 1)]
        C = 1/(1+u) if k <= 10 else 2*(1-u)/(1+u)
        for h in range(8):
            assert success(rows, a/(a+b), h+1, 0) == (1+C*u**h)/2
    print(f"B5-B6  finite horizon {fixed}, stationary penultimate {best_old}")


def many_states():
    # 状态 0 短暂，1—4 是周期二闭类。另验始终保留首位、末位、整体奇偶。
    examples = [
        ([0, 3, 4, 1, 2], [1, 4, 3, 2, 1]),
        ([1, 1, 2], [2, 1, 2]),
        ([0, 0], [1, 1]),
        ([0, 1], [1, 0])]
    for index, (left, right) in enumerate(examples):
        n = 9
        eye = np.eye(len(left))
        K0, K1 = eye[left], eye[right]
        P, G = (K0+K1)/2, (K1-K0)/2
        counts = np.zeros((n, len(left)))
        for w in product((0, 1), repeat=n):
            s = 0
            for bit in w:
                s = (left, right)[bit][s]
            counts[:, s] += 2*np.array(w)-1
            if index == 3:
                assert s == sum(w)%2
        for i in range(n):
            v = eye[0] @ np.linalg.matrix_power(P, i) @ G @ np.linalg.matrix_power(P, n-1-i)
            np.testing.assert_allclose(v, counts[i]/2**n)
            if index:
                assert sum(abs(v)) == int((index == 1 and i == 0) or (index == 2 and i == n-1))
    print("B7  conditional distributions agree, parity retained with zero one-bit bias")


if __name__ == "__main__":
    suffixes()
    windows()
    onebit()
    random_rows()
    many_states()
