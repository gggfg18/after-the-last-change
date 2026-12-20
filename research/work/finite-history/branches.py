"""附录 C，直接乘投影和酉矩阵，不依赖命题清单或其他脚本。"""
from itertools import product
from math import pi, sqrt
import numpy as np


def near(x, y, tol=1e-10):
    np.testing.assert_allclose(x, y, atol=tol, rtol=tol)


def root(mat):
    eig, vec = np.linalg.eigh(mat)
    assert min(eig) >= -1e-11
    eig[eig < 1e-12] = 0
    return (vec * np.sqrt(eig)) @ vec.conj().T


def gram(cols):
    return cols.conj().T @ cols


def fourier(m):
    x = np.arange(m)
    return np.exp(2j * pi * np.outer(x, x) / m) / sqrt(m)


def trace_product(a, b):
    return np.trace(a @ b).real


def mixed(d=5):
    f, eye = fourier(d), np.eye(d)
    histories = []
    success = 0.0
    for i, j in product(range(d), repeat=2):
        start = np.outer(eye[:, i], eye[:, i])
        final = np.outer(f[:, j], f[:, j].conj())
        v = final @ start / sqrt(d)
        histories.append(v.ravel())
        near(v @ v.conj().T, final / d**2)
        if i == 0:
            success += trace_product(final, v @ v.conj().T)
    near(gram(np.column_stack(histories)), np.eye(d*d) / (d*d))
    near(success, 1/d)
    print("C1 mixed, histories, recovered:", len(histories), success)


def subsets(mat):
    """穷举全部并集权和两组不交集合之间的交叉和。"""
    n = len(mat)
    off = mat - np.diag(np.diag(mat))
    bits = np.array(list(product((0, 1), repeat=n)))
    diff = np.max(np.abs(np.sum((bits @ off) * bits, axis=1)))
    sets = np.array(list(product((0, 1, 2), repeat=n)))
    crossing = np.max(np.abs(np.sum(((sets == 1) @ off) * (sets == 2), axis=1)))
    return diff, crossing


def stationary(n=9):
    # 两维确定性翻转，另两维 Hadamard；初态含扇区间相干项。
    w = 0.37
    u = np.zeros((4, 4))
    u[:2, :2] = [[0, 1], [1, 0]]
    u[2:, 2:] = np.array([[1, 1], [1, -1]]) / sqrt(2)
    p = [np.diag([1, 0, 1, 0]), np.diag([0, 1, 0, 1])]
    v = np.array([sqrt(w/2), sqrt(w/2), sqrt((1-w)/2), sqrt((1-w)/2)])
    states = [a @ v for a in p]
    for i in range(1, n+1):
        if i > 1:
            states = [a @ u @ s for s in states for a in p]
        mat = np.column_stack(states)
        weights = np.sum(np.abs(mat)**2, axis=0)
        near(weights.sum(), 1)
        near(np.sum(np.abs(mat[2:])**2, axis=0), (1-w)/2**i)
        upper = sum(sorted(weights, reverse=True)[:4])
        if i >= 2:
            near(upper, w + 4*(1-w)/2**i)
        if i <= 3:
            delta, _ = subsets(gram(mat))
            b = sum(np.sqrt(weights))
            assert b*b/(4*pi*4)-1 <= delta + 1e-11
            assert delta < b*b-1 + 1e-11
            if i > 1:
                assert delta >= previous - 1e-11
            previous = delta
    print("C2 C3  deterministic mass, n, upper:", w, n, upper)


def branches(q, eta):
    m = len(q)
    b1 = root(np.eye(m) + eta*q)
    b2 = root(np.eye(m) - eta*q)
    first = np.vstack([b1, b2]) / sqrt(2)
    near(gram(first), np.eye(m))
    psi = first.sum(axis=1) / sqrt(m)
    first_read = first * (first.conj().T @ psi)
    last = np.diag([1]*m + [0]*m)
    cols = np.column_stack([last @ first_read, (np.eye(2*m)-last) @ first_read])
    near(cols.sum(axis=1), psi)
    mat = gram(cols)
    near(np.diag(mat), 1/(2*m))
    near(mat[:m, :m] * (2*m), np.eye(m) + eta*q)
    near(mat[m:, m:] * (2*m), np.eye(m) - eta*q)
    guess = np.mean(np.diag(root(2*m*mat)).real**2)
    return mat, np.linalg.norm(last @ psi)**2, guess


def precision():
    for k in (1, 2, 5, 12):
        f = fourier(k)
        o = np.zeros_like(f)
        q = np.block([[o, f], [f.conj().T, o]])
        for eta in (0.1, 0.5, 1):
            mat, _, pg = branches(q, eta)
            n = len(mat)
            eps = np.max(np.abs(n*mat - np.eye(n)))
            near(eps, eta/sqrt(k))
            near(pg, (1 + sqrt(1-eta*eta))/2)
            assert 1-pg <= (n-1)*eps**2 + 1e-10
    for m in (2, 3, 8, 20):
        q = (np.ones((m, m)) - np.eye(m))/(m-1)
        mat, outcome, pg = branches(q, 1)
        near(outcome, 1)
        near(np.trace(mat[:m, :m]), 0.5)
        assert 1-pg <= (2*m-1)/(m-1)**2 + 1e-10
        if m <= 3:
            near(subsets(mat)[0], 0.5)
        print("C4 C5  M, guess, coherent final weight:", 2*m, pg, outcome)
    q = np.array([[0, 1j], [-1j, 0]])
    mat, _, pg = branches(q, 1)
    delta, crossing = subsets(mat)
    near(delta, 0)
    near(crossing, 0.5)
    near(pg, 0.5)
    print("C6  real union gap, complex crossing, guess:", delta, crossing, pg)


if __name__ == "__main__":
    mixed()
    stationary()
    precision()
