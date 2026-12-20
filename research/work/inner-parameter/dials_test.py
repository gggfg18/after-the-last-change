"""C5–C9 的有限矩阵算例。无外部数据，不以网格模拟同轨零测结论。"""
from itertools import product

import numpy as np
from scipy.linalg import lstsq


TAU = 2 * np.pi
V = np.array([1., np.sqrt(2.)])
N = np.array(list(product((0, 1), repeat=2)))
H = np.diag(N @ V)
I = np.eye(4)
P = np.eye(16)[:, [3, 6, 9, 12]]  # 列为 |n,r-n>，P^* P=I
PLUS = np.ones(4) / 2


def close(a, b, tol=2e-11):
    error = np.max(np.abs(np.asarray(a) - b))
    if not error <= tol:
        raise AssertionError((error, tol))


def check(condition):
    if not condition:
        raise AssertionError("Dials check failed")


def phase(x):
    """x 为末维长 2 的相位数组，返回读头算符密度。"""
    z = np.exp(-1j * (x @ N.T))
    return z[..., :, None] * z.conj()[..., None, :]


def effect(theta, M):
    return P.T @ np.kron(phase(theta), M) @ P


def log_test():
    # 直接从 C1 压缩算符出发，按 C5 的两能级叠加态核算。
    psi = np.array([0, 1, 1, 0]) / np.sqrt(2.)
    w = 0.37
    M = I / 2
    M[1, 2] = M[2, 1] = w
    D = 1j * (H @ M - M @ H)
    gap = np.min(np.diff(np.sort(np.diag(H))))
    eta = np.linalg.norm(D, 2)
    close(eta, w * gap)
    t = 1.843
    U = np.diag(np.exp(1j * t * np.diag(H)))
    angles = TAU * np.arange(8) / 8
    values, slopes = [], []
    for point in product(angles, repeat=2):
        x = np.array(point)
        close(effect(x, I), I)
        close(effect(x + V*t, M), effect(x, U @ M @ U.conj().T))
        close(effect(x, H / 3), effect(np.zeros(2), H / 3))
        q = psi @ effect(x, M) @ psi
        slope = psi @ effect(x, D) @ psi
        close(q, .5 + w * np.cos(x[0] - x[1]))
        close(slope, w * gap * np.sin(x[0] - x[1]))
        values.append(q.real)
        slopes.append(slope.real)
    # 8 格对这里的二次三角多项式积分精确。
    close(np.var(values), w**2 / 2)
    close(gap**2 * np.var(values), np.mean(np.square(slopes)))
    check(np.mean(np.square(slopes)) <= eta**2)
    y = TAU * (np.arange(8192) + .5) / 8192
    advantage = np.mean(np.abs(w * np.cos(y)))
    close(advantage, 2*w / np.pi, 1e-8)
    check(advantage <= eta / gap)
    print(f"C5 log: advantage = {2*w/np.pi:.8f}, bound = {eta/gap:.8f}")


def joint_test():
    # C6、C7。乘积读头的差变量均匀权重与态的概率密度分开核算。
    x = np.array([.245, 3.51])
    grid = TAU * np.array(list(product(range(7), repeat=2))) / 7
    at = phase(x)
    out = np.array([P.T @ np.kron(at, phase(x + u)) @ P for u in grid])
    close(out, phase(-grid))
    close(out.mean(axis=0), I)
    close(PLUS @ out @ PLUS, (1 + np.cos(grid)).prod(axis=1))
    print("C6-C7: compressed density, normalization and nonuniform joint law OK")
    # C8。四个公平位给出的权重，不能直接替代态的结果概率。
    omega = np.array([1., V[1], V[1]-1, V[1]+1])
    bits = np.array(list(product((0, 1), repeat=4)))
    for L in (-1000, 1000):
        times = L + np.pi * (bits / omega).sum(axis=1)
        check(np.all(np.sign(L) * times > 980))
        offsets = np.outer(times, V) % TAU
        close(phase(x + offsets).mean(axis=0), I)
        close(phase(x - offsets).mean(axis=0), I)
        J = np.array([P.T @ np.kron(at, phase(x + u)) @ P for u in offsets])
        close(J, phase(-offsets))
        close(J.mean(axis=0), I)
        close(PLUS @ J @ PLUS, (1 + np.cos(offsets)).prod(axis=1))
        print(f"C8: T in [{times.min():.6f}, {times.max():.6f}], both marginals OK")


# C9。用实际矩形的解析积分，匹配压缩前全部矩阵元。
# (k,l) 为两边矩阵元的指标差，81 对遍历了 16 x 16 矩阵中的全部不同频率。
DIFF = np.array(list(product((-1, 0, 1), repeat=2)))
K = np.repeat(DIFF, 9, axis=0)
L = np.tile(DIFF, (9, 1))


def integral(k, a, b):
    """积分 exp(-ikx) dx/(2*pi)，空交集记为零。"""
    width = np.maximum(b - a, 0.)
    return width / TAU * np.exp(-.5j*k*(a+b)) * np.sinc(k*width/TAU)


def rectangle(offsets, box1, box2):
    # 第一坐标为样本，第二坐标为矩阵指标。box1、box2 各为二维矩形。
    target = np.ones(len(K), complex)
    rows = np.exp(-1j * (offsets @ L.T))
    for j in range(2):
        a, b = box1[j]
        c, d = box2[j]
        k, l = K[:, j], L[:, j]
        target *= integral(k, a, b) * integral(l, c, d)
        u = offsets[:, j, None]
        # x 落在 [a,b] 且 (x+u) mod 2pi 落在 [c,d]，只需两份平移。
        rows *= sum(integral(k+l, np.maximum(a, c-u+z),
                             np.minimum(b, d-u+z)) for z in (0., TAU))
    return rows, target


def comparison_test(sign):
    # 候选点在遥远的同一条半轨上。只检验这两组矩形和一个复连续函数。
    i, j = np.indices((32, 41))
    times = sign * TAU * (180 + j + i/32).ravel()
    check(np.all(sign * times > 1000))
    offsets = np.outer(times, V) % TAU
    moments = np.exp(1j * (offsets @ DIFF.T))
    data = [(moments, (DIFF == 0).all(axis=1))]
    data.append(rectangle(offsets, [(0., 3.3), (.5, 5.9)], [(1., 5.), (.8, 4.)]))
    data.append(rectangle(offsets, [(1.4, 5.8), (0., 3.1)], [(.3, 5.1), (1., 6.)]))
    # exp(i p·(phi-theta)) 的实部和虚部，p=(2,1)。乘积读法目标为零矩阵。
    p = np.array([2, 1])
    data.append((np.exp(1j * (offsets @ (p-L).T)) * ((K+L) == 0).all(axis=1),
                 np.zeros(len(K))))
    A = np.hstack([block for block, _ in data]).T
    b = np.concatenate([target for _, target in data])
    A, b = np.vstack([A.real, A.imag]), np.r_[b.real, b.imag]
    # 本例选择足够多的候选点，最小范数解本身可作概率权重。
    weights = lstsq(A, b, cond=1e-11, lapack_driver="gelsy")[0]
    check(np.all(weights > 1e-5))
    weights /= weights.sum()
    close(A @ weights, b, 2e-10)
    close(np.einsum("s,sij->ij", weights, phase(-offsets)), I, 2e-10)
    label = "T > 1000" if sign > 0 else "T < -1000"
    print(f"C9: {label}, {len(weights)} positive weights, all matrix tests matched to 2e-10")


if __name__ == "__main__":
    log_test()
    joint_test()
    for direction in (-1, 1):
        comparison_test(direction)
