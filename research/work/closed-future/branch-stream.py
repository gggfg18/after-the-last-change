"""Deterministic finite checks for D3, D5 and D8–D12. Run python -B -W error."""
from collections import defaultdict
from math import cos, pi, sin, sqrt

import numpy as np


def test_signed():
    for angle in [.1, .3, .7, 1.1]:
        c, s = cos(angle), sin(angle)
        A = np.array([[c, -s], [s, c]])
        B = abs(A) @ abs(A.T)
        for k in range(1, 10):
            pred = ((c + s) ** (2*k) + (c - s) ** (2*k)) / 2
            assert np.isclose(pred, np.linalg.matrix_power(B, k)[0, 0])


def move(mask, b):
    if not mask or b is None:
        return mask << 1
    a = (mask & -mask).bit_length() - 1
    last = mask.bit_length() - a + b - 1
    return (mask << 1 if a < last else mask >> a if a == last else mask)


def actual(n, b):
    # Columns are normalised branches. Sum all toggling paths directly.
    size = 1 << n
    h = np.array([[1., 1.], [1., -1.]]) / sqrt(2)
    paths = defaultdict(lambda: np.zeros((2, size)))
    for path in range(size):
        x = y = 0
        spin = np.array([cos(pi/8), sin(pi/8)])
        for j in range(n):
            x, y = move(y, b), x
            spin = h @ spin
            if (path >> j) & 1:
                x ^= 1
                spin[1] *= -1
        signs = np.array([1 - 2 * (int.bit_count(i & path) % 2) for i in range(size)])
        paths[x, y] += np.outer(spin, signs) / sqrt(size)
    return paths


def test_register():
    for n in range(3, 9):
        reference = actual(n, None)
        cols = np.concatenate(list(reference.values()))
        assert np.allclose(cols.T @ cols, np.eye(1 << n))
        for b in range(1, 4):
            branches = actual(n, b)
            assert np.allclose(sum((v*v).sum(axis=0) for v in branches.values()), 1)
            overlap = sum((reference[key]*v).sum(axis=0) for key,v in branches.items())
            worst = 2 - 2 * overlap.mean()
            assert 1 - (overlap**2).mean() <= worst + 1.e-12
            if n == 8 and b == 1:
                assert worst > .001
                print("D5 n=8 b=1 decoder probability", round((overlap**2).mean(), 8))


def trig(x, L, derive=False):
    k = np.arange(1, L)
    t = x[:, None] * k
    if derive:
        return np.column_stack((x*0, -k*np.sin(t), k*np.cos(t)))
    return np.column_stack((x*0+1, np.cos(t), np.sin(t)))


def test_polynomial():
    for L in range(1, 26):
        nodes = np.arange(L) * 2*pi / L
        design = np.vstack((trig(nodes,L), trig(nodes[1:],L,True)))
        coeff = np.linalg.solve(design, np.r_[nodes, np.ones(L-1)])
        assert np.isclose(coeff[0], pi*(1-1/L))
        x = np.linspace(0, 2*pi, 2001)
        assert np.all(trig(x, L) @ coeff <= x + 1.e-10)
        assert np.all(abs(coeff[L:] + 2 / np.arange(1,L)) <= 2*pi/L + 1.e-10)


def test_shapes(M):
    size = 1 << M
    def advance(i):
        if i.bit_length() < M:
            return i << 1
        return i // (i & -i)

    right = np.array([advance(i) for i in range(size)])
    assert np.array_equal(np.sort(right), np.arange(size))
    costs = np.zeros(size)
    for i in range(1, size):
        pos = 0
        for j in range(M):
            pos = right[pos] ^ ((i >> j) & 1)
        assert pos == int(format(i, "0%db" % M)[::-1], 2)
        orbit = [pos]
        while right[orbit[-1]] != pos:
            orbit.append(right[orbit[-1]])
        L = M - i.bit_length() + (i & -i).bit_length()
        assert L == len(orbit)
        costs[i] = np.mean(np.arange(L) * (2*pi/L))
    assert np.isclose(costs.mean(), pi*(.5 - 1/size))
    for j in range(M):
        assert np.isclose(costs[1 << j] / 2, pi*(1-1/M)/2)


def test_weak(M):
    size, r = 1 << M, 1 / (4*sqrt(M))
    J = np.zeros((size, size))
    for j in range(M-1):
        for tail in range(0, size, 4 << j):
            J[tail + (3 << j), tail] = J[tail + (1 << j), tail + (2 << j)] = r
    J = J - J.T
    assert np.linalg.eigvalsh(np.eye(size)+1j*J).min() > -1.e-10
    assert np.allclose(J[::2, ::2], J[:size//2, :size//2])
    toggle = np.arange(size) ^ (size//2)
    assert np.allclose(J[toggle][:,toggle], J)
    assert sum((M-k)*J[1, 1 << k]**2 for k in range(1,M)) <= 1
    increments = np.zeros(M+1)
    for j in range(1, M+1):
        l = 1 << (j-1)
        assert np.allclose(J[:l,:l], J[l:l*2,l:l*2])
        increments[j] = (J[:l, l:l*2]**2).sum()/l
    assert np.isclose(increments.sum(), (J*J).sum()/size)
    for k in range(1,M):
        for n in range(1,M-k+1):
            z = np.arange(1 << n)
            rhs = sum(2**(j-n)*increments[j] for j in range(k+1, n+k+1))
            assert J[z, z << k].mean()**2 <= rhs + 1.e-12


def test_prefix_signs(M, cutoff=None):
    size = 1 << M
    a = np.array([0., 1., .5, 1/3])
    a /= np.linalg.norm(a)

    def weight(t):
        return (-1)**(t//2) * max(0., 1 - 3*np.log(1+t)/np.log(cutoff or M))

    if cutoff is not None: assert weight(2)<0 and weight(0)>0
    edges = [(i,j) for i in range(M) for j in range(i+1,min(M,i+4))]
    J = np.zeros((size, size))
    for i,j in edges:
        u, v = 1 << i, 1 << j
        for col in range(size):
            t = int.bit_count(col % u)
            J[col ^ u ^ v, col] += a[j-i] * weight(t) * (-1 if col & u else 1)
    assert np.allclose(J, -J.T)
    assert np.allclose(J[::2, ::2], J[:size//2,:size//2])
    last = np.arange(size) ^ (size//2)
    assert np.allclose(J[last][:,last], J)
    for k in range(1,M):
        assert np.isclose(J[1,1 << k], a[k] if k < len(a) else 0)
    for i,j in edges:
        first = (1 << i) + (1 << j)
        for p,q in edges:
            if p <= j:
                continue
            later = (1 << p) + (1 << q)
            for col in range(size):
                if col & later or (col & first) not in (0,first):
                    continue
                row = col ^ first ^ later
                t = int.bit_count(col % (1 << p))
                d = -2 if col & first else 2
                direct = sum(J[row,mid]*J[mid,col] for mid in (col ^ first,col ^ later))
                rhs = J[col ^ first,col] * a[q-p]*(weight(t) + weight(t+d))
                assert np.isclose(direct,rhs)


if __name__ == "__main__":
    test_signed()
    test_register()
    test_polynomial()
    for length in range(1, 9):
        test_shapes(length)
        test_weak(length)
    for length in (5, 8, 9):
        test_prefix_signs(length)
    test_prefix_signs(8,10**10)
    print("D3, D5, D8, D9, D11, D12, D14 finite checks passed.")
