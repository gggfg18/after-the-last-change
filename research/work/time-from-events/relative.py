"""Finite checks for C2--C10. Standard library, no network or files."""
from cmath import exp
from fractions import Fraction as F
from itertools import combinations, permutations
from math import gcd, pi, sqrt


def near(x, y=0, tol=2e-11):
    assert abs(x-y) < tol, (x, y)


def phase(q):
    return exp(2j*pi*float(q))


def dot(x, y):
    return sum(a.conjugate()*b for a,b in zip(x,y))


def wave(levels, t):
    return tuple(phase(-t*x)/sqrt(len(levels)) for x in levels)


def check_four():
    for m in range(4, 102, 2):
        e = (0, 1, m, m+1)
        alt = (1, m, m+1, 0)
        x = F(1,2*m)
        y = F(1,2)-x
        times = (0,x,F(1,2),F(1,2)+x)
        others = (0,y,F(1,2),F(1,2)+y)
        assert y/x == m-1
        assert sorted(e) == sorted(alt)
        for energies in (e, alt):
            assert sorted(m+1-z for z in energies) == list(e)
        basis = [wave(e,t) for t in times]
        for j, v in enumerate(basis):
            near(abs(dot(v,wave(alt,others[j]))),1.)
            for k, w in enumerate(basis):
                near(dot(v,w), float(j == k))
    # Independently find *all* four-point orbits up to integer bandwidth 12.
    # If four unit phases sum to zero they admit an antipodal pairing.
    pairings = (((0,1),(2,3)), ((0,2),(1,3)), ((0,3),(1,2)))
    count = 0
    for tail in combinations(range(1,13),3):
        if gcd(*tail) != 1:
            continue
        e = (0,)+tail
        roots = set()
        for (i,j),(l,k) in pairings:
            a, b = e[j]-e[i], e[k]-e[l]
            for p in range(1,2*a,2):
                t = F(p,2*a)
                if (t*b) % 1 == F(1,2):
                    roots.add(t)
        seen = {tr for tr in combinations(sorted(roots),3)
                if all(v-u in roots for u,v in combinations(tr,2))}
        ev, od = ([x for x in e if x % 2 == r] for r in (0,1))
        predicted = set()
        if len(ev) == len(od):
            a, b = ev[1]-ev[0], od[1]-od[0]
            g = gcd(a,b)
            if (a//g)%2 and (b//g)%2:
                predicted = {(F(p,2*g), F(1,2), F(p+g,2*g)) for p in range(1,g,2)}
        assert predicted == seen, (e, predicted, seen)
        count += 1
    print(f"C2-3: 49 pairs of clocks and {count} primitive four-level spectra checked.")


def compatible(sigma, p):
    # Check all edges of the overlap graph after a spanning-forest phase fit.
    n = len(p)
    d = [None]*n
    for i in range(n):
        if d[i] is not None:
            continue
        d[i] = 1.
        todo = [i]
        while todo:
            j = todo.pop()
            for k in range(n):
                a = sigma[j][k]
                b = sigma[p[j]][p[k]]
                if abs(abs(a)-abs(b)) > 1e-11:
                    return False
                if abs(a) < 1e-11:
                    continue
                if d[k] is None:
                    d[k] = d[j]*(b/a).conjugate()
                    todo.append(k)
                elif abs(d[j]*d[k].conjugate()*a-b) > 1e-11:
                    return False
    return True


def check_cycles():
    counts = []
    for n in range(3,9):
        prob = [2**k/(2**n-1) for k in range(n)]
        phases = [phase((j*j+.73*j)/7) for j in range(n)]
        sigma = [[sum(z*phase((i-j)*k/n) for k,z in enumerate(prob))
                  *phases[i]*phases[j].conjugate()/n for j in range(n)] for i in range(n)]
        all_ok = [[.4/n+.6*(i == j)/n for j in range(n)] for i in range(n)]
        found = set()
        for order in permutations(range(1,n)):
            ring = (0,)+order
            p = [0]*n
            for i,j in zip(ring,order+(0,)):
                p[i] = j
            assert compatible(all_ok, p)
            if compatible(sigma,p):
                found.add(tuple(p))
        expected = {tuple((j+k)%n for j in range(n)) for k in range(1,n) if gcd(k,n)==1}
        assert found == expected
        counts.append(len(found))
    # Phases matter even when all the magnitudes allow every cycle.
    sigma = [[(.25 if i == j else .025) for j in range(4)] for i in range(4)]
    sigma[0][1], sigma[1][0] = .025j, -.025j
    assert not compatible(sigma,(1,2,3,0))
    p = (.5, 1/3, 1/6)
    def system(cut,t):
        return tuple(sqrt(z)*phase((k-cut)%3*t/3) for k,z in enumerate(p))
    for t in range(6):
        near(abs(dot(system(0,t), system(1,t))),1.)
    near(dot(system(0,.5),system(1,.5)))
    print(f"C4-6: cycle counts for n=3..8 are {counts}. Half-step overlap is zero.")


def check_rank():
    # Work in the product energy basis, independently transform each clock block
    # to the pointer basis, then recover the actual conditional density matrices.
    for n in range(2,10):
        for d in range(1,n+1):
            r = n-d+1
            p = [2**j/(2**d-1) for j in range(d)]
            mixtures = [[(t-a, a, sqrt(p[a])) for a in range(d)] for t in range(d-1,n)]
            assert all(all(i+a == t for i,a,v in w) for t,w in enumerate(mixtures,d-1))
            pt = {}
            for t, w in enumerate(mixtures):
                near(sum(v*v for i,a,v in w),1.)
                for i,a,v in w:
                    for k,b,u in w:
                        key = ((k,a),(i,b))
                        pt[key] = pt.get(key,0.) + v*u/r
            near(sum(abs(x)**2 for x in pt.values()), 1/r)
            for j in range(n):
                vectors = [[phase(j*i/n)*v/sqrt(n) for i,a,v in w] for w in mixtures]
                for a in range(d):
                    for b in range(d):
                        block = sum(c[a]*c[b].conjugate() for c in vectors)/r
                        target = sqrt(p[a]*p[b])*phase(j*(b-a)/n)/n
                        near(block, target)
            near(.5*(r*abs(1/r-1/n)+(n-r)/n), (d-1)/n)
            if d > 1:
                # Partial transpose has a 2 x 2 principal minor with a zero
                # diagonal entry and nonzero off-diagonal (total energy d-2).
                left, right = (d-2,0), (d-1,1)
                determinant = (pt.get((left,left),0.)*pt.get((right,right),0.)
                               - abs(pt[left,right])**2)
                assert determinant < 0
    # Four phase points integrate products of degree at most two exactly.
    # Compare the conditional mixed-state X mean in the separable example C8.
    for sign in (-1,1):
        samples = [phase(j/4).real for j in range(4)]
        weights = [(1+sign*x)/2 for x in samples]
        near(sum(w*x for w,x in zip(weights,samples))/sum(weights), sign/2)
    print("C7-8: 44 saturating rank examples and the separable mixed-branch example checked.")


def lifts(n, active, totals):
    """Return integer energy lifts, or None. Unimodular row and column reduction."""
    width = 3*n
    M = []
    for t in totals:
        for a in active:
            k = (t-a) % n
            row = [0]*(width+1)
            row[k] = row[n+a] = 1
            row[2*n+t] = -1
            row[-1] = (t-a-k)//n
            M.append(row)
    cols = [[int(i == j) for i in range(width)] for j in range(width)]
    rank = 0
    for i in range(min(width, len(M))):
        def swap_col(j):
            cols[i], cols[j] = cols[j], cols[i]
            for row in M:
                row[i], row[j] = row[j], row[i]

        nz = next(((s,u) for s in range(i,len(M))
                   for u in range(i,width) if M[s][u]), None)
        if nz is None:
            break
        s, u = nz
        M[i], M[s] = M[s], M[i]
        swap_col(u)
        while True:
            restart = False
            for s in range(i+1,len(M)):
                if M[s][i]:
                    q = M[s][i]//M[i][i]
                    M[s] = [x-q*y for x,y in zip(M[s],M[i])]
                    if M[s][i]:
                        M[i], M[s] = M[s], M[i]
                        restart = True
                        break
            if restart:
                continue
            for u in range(i+1,width):
                if M[i][u]:
                    q = M[i][u]//M[i][i]
                    for row in M:
                        row[u] -= q*row[i]
                    cols[u] = [x-q*y for x,y in zip(cols[u],cols[i])]
                    if M[i][u]:
                        swap_col(u)
                        restart = True
                        break
            if not restart:
                break
        if M[i][-1] % M[i][i]:
            return None
        rank += 1
    if any(row[-1] for row in M[rank:]):
        return None
    diag = [M[i][-1]//M[i][i] for i in range(rank)]
    v = [j%n + n*sum(c*col[j] for c,col in zip(diag,cols)) for j in range(width)]
    x, y, z = v[:n], v[n:2*n], v[2*n:]
    assert all(x[(t-a)%n]+y[a] == z[t] for t in totals for a in active)
    return x, y, z


def check_lifts():
    # For two frequencies, test the complete classification for every subset.
    count = 0
    for n in range(2,9):
        for g in range(1,n):
            h = gcd(n,g)
            best = 0
            for mask in range(1,1 << n):
                T = [t for t in range(n) if mask & (1 << t)]
                no_cycle = all(any(k not in T for k in range(i,n,h)) for i in range(h))
                ok = lifts(n,(0,g),T) is not None
                assert ok == no_cycle, (n,g,T)
                if ok:
                    best = max(best,len(T))
                count += 1
            assert best == n-h
    A = (0,1,3)
    assert lifts(7,A,(0,1,2,3)) is not None
    assert lifts(7,A,(0,1,2,4)) is None
    summary = [sum(lifts(7,A,T) is not None for T in combinations(range(7),r))
               for r in range(1,8)]
    assert summary == [7,21,35,21,0,0,0]
    print(f"C9-10: {count} two-frequency lift tests. Seven-step feasible counts by rank {summary}.")


if __name__ == "__main__":
    check_four()
    check_cycles()
    check_rank()
    check_lifts()
