"""J2: every directed graph on four sectors, exact supports and witness checks."""
from itertools import product
from math import pi
import numpy as np


def reach(active, edges):
    # The span of the image of the ideal of a set S of full matrices under
    # a sector reset has support f^{-1}(S). Inner Kraus compressions isolate
    # each new block. One distinguished active block suffices.
    seen = 1 << active
    for _ in range(4):
        new = seen
        for i, j in edges:
            pre = seen & ~(1 << i)
            if seen >> j & 1:
                pre |= 1 << i
            new |= pre
        if new == seen:
            return seen
        seen = new
    raise AssertionError("not stabilized")


def physical_paths(start, edges, active):
    # Enumerate simple operational paths in the forward direction.
    for d in range(4):
        for mid in product(range(4),repeat=d):
            v = (start,)+mid
            if len(set(v))!=len(v) or v[-1]!=active:
                continue
            if all(a in edges for a in zip(v,v[1:])):
                return v
    return ()


def witness(path):
    # Start each sector with a full-rank mixed bit. 'Plus' preparation here
    # is the positive branch of the plus projector, not a free reset.
    p = np.ones((2,2),complex)/2
    ro = np.zeros((4,2,2),complex)
    ro[path[0]] = p @ (np.eye(2)/2) @ p
    for i, j in zip(path,path[1:]):
        ro[j] += ro[i]
        ro[i] = 0
    u = np.diag([1,np.exp(1j*pi)])
    old = np.trace(p @ ro.sum(axis=0)).real
    ro[3] = u @ ro[3] @ u.conj().T
    new = np.trace(p @ ro.sum(axis=0)).real
    assert abs(old-.5)<1e-14 and abs(new)<1e-14


if __name__ == "__main__":
    possible = [(i,j) for i in range(4) for j in range(4) if i!=j]
    counts = [0]*5
    for mask in range(1<<len(possible)):
        edges = [e for k,e in enumerate(possible) if (mask>>k)&1]
        domain = reach(3,edges)
        for start in range(4):
            path = physical_paths(start,edges,3)
            assert bool(path)==bool(domain>>start&1)
            counts[len(path)] += 1
            if path:
                witness(path)
    assert sum(counts)==16384 and min(counts)>0
    print("J2: 4096 directed graphs, 16384 sector cases;"
          " unreachable, 0, 1, 2, 3 permitted jumps:", counts)
