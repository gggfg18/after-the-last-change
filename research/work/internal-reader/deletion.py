"""F1–F6 checks. Work directly in the Fock space of the Gram span of
the finitely many f_t and one auxiliary mode. This is not a finite-energy
Hamiltonian reproducing the whole continuous-time law."""
from itertools import combinations
from math import atan, exp, log, log1p, pi, sqrt
import numpy as np
from scipy.integrate import quad


def pair(gap, cutoff=None):
    """Vacuum two-point function in units gamma=1."""
    if gap == 0:
        return 1+0j
    if gap < 0:
        return pair(-gap,cutoff).conjugate()
    top = np.inf if cutoff is None else cutoff
    norm = pi/2 if cutoff is None else atan(cutoff)
    def part(kind):
        return quad(lambda x:1/(1+x*x), 0., top, weight=kind, wvar=gap,
                    limit=300, limlst=300, epsabs=1e-12,epsrel=1e-12)[0]/norm
    co = part('cos')
    if cutoff is None:
        assert abs(co-exp(-gap)) < 1e-10
    return complex(co,part('sin'))


def adj(a):
    return a.conj().T


def creators(m):
    # Ordered occupation-number basis, sign given by occupied earlier modes.
    d = 2**m
    out = []
    for j in range(m):
        c = np.zeros((d,d),complex)
        bit = 1<<j
        for x in range(d):
            if x & bit == 0:
                c[x+bit,x] = (-1)**((x&(bit-1)).bit_count())
        out.append(c)
    return np.array(out)


def probes(ts, cutoff=None):
    G = np.array([[pair(t-s,cutoff) for t in ts] for s in ts])
    f = adj(np.linalg.cholesky(G))
    cs = creators(len(ts)+1)
    E = cs[-1]+adj(cs[-1])
    Z = []
    for v in f.T:
        c = np.einsum("i,ijk->jk",v,cs[:-1])
        Z.append(1j*E@(c+adj(c)))
    unit = np.eye(len(E),dtype=complex)
    for j,x in enumerate(Z):
        assert np.allclose(x,adj(x)) and abs(x[0,0])<1e-11
        for k,y in enumerate(Z):
            assert np.allclose(x@y+y@x,2*G[j,k].real*unit)
            assert abs((x@y)[0,0]-G[j,k])<1e-10
    return Z


def histories(Z):
    rows = {():np.eye(len(Z[0]),dtype=complex)[0]}
    for z in Z:
        rows = {old+(a,):(w+a*(z@w))/2 for old,w in rows.items() for a in (-1,1)}
    return rows


def probabilities(rows):
    ans = {label:float(np.vdot(v,v).real) for label,v in rows.items()}
    assert abs(sum(ans.values())-1)<1e-10
    return ans


def classical(ts):
    ans = {(-1,):.5, (1,):.5}
    for u,v in zip(ts,ts[1:]):
        ans = {old+(a,):p*(1+old[-1]*a*exp(u-v))/2 for old,p in ans.items() for a in (-1,1)}
    return ans


def tv(lhs,rhs):
    return sum(abs(lhs[k]-rhs[k]) for k in lhs)/2


def check_all(ts):
    Z = probes(ts)
    vectors = histories(Z)
    full = probabilities(vectors)
    assert tv(full,classical(ts)) < 1e-10
    for size in range(1,len(Z)):
        for retained in combinations(range(len(Z)),size):
            branches = histories([Z[i] for i in retained])
            direct = probabilities(branches)
            summed = dict.fromkeys(direct,0.)
            for key,p in full.items():
                summed[tuple(key[i] for i in retained)]+=p
            assert tv(direct,summed)<1e-10
            if size<=3:
                for x,y in combinations(branches.values(),2):
                    assert abs(np.vdot(x,y).real)<1e-10
    return vectors


def weak(z):
    r = exp(-z)
    S = [pair(j*z).imag for j in range(5)]
    def A(j):
        return (1+r*r)*S[j]-r*(S[j-1]+S[j+1])
    def B(j):
        return S[j]-r*S[j-1]
    four = check_all([0,z,2*z,3*z])
    five = check_all([0,z,2*z,3*z,4*z])
    j4 = np.vdot(four[(-1,1,-1,1)],four[(1,1,1,1)])
    j5 = np.vdot(five[(1,-1,1,-1,1)],five[(1,1,1,1,1)])
    assert abs(j4+(A(1)*B(1)-A(2)*B(2)+A(1)*B(3))/16)<1e-10
    assert abs(j5+(A(1)**2-A(2)**2+A(1)*A(3))/32)<1e-10
    if z==20:
        assert j4.real < -4e-5 and j5.real < -2e-5
    print("spacing",z,"four and five cross terms",j4.real,j5.real)


def cutoff_test():
    for cutoff in (8.,25.,80.):
        ts = [0.,.25/cutoff,1/cutoff,3/cutoff,.7]
        exact = classical(ts)
        actual = probabilities(histories(probes(ts,cutoff)))
        delta = 2*atan(1/cutoff)/pi
        assert tv(exact,actual)<(len(ts)-1)*delta
        E = quad(lambda w:w/(1+w*w),0,cutoff)[0]/(2*atan(cutoff))
        assert abs(E-log1p(cutoff**2)/(2*pi*(1-delta)))<1e-11
        print("cutoff",cutoff,"TV",tv(exact,actual),"first read energy",E)
    for eps in (1e-5,1e-10,1e-20):
        cutoff = 8/(pi*eps)
        e = log1p(cutoff**2)/(4*atan(cutoff))
        assert abs(e-log(1/eps)/pi)<1
        cap = log1p(cutoff**2)/(2*pi)+cutoff*atan(1/cutoff)/pi
        assert abs(cap-log(cutoff)/pi)<.32


if __name__=="__main__":
    check_all([0.,.2,.8,1.4,2.5])
    for z in (.9,4.,20.):
        weak(z)
    cutoff_test()
    print("F1–F6 checks passed.")

