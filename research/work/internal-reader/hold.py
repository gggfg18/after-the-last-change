"""C1–C7 numerical checks. None of the finite grids substitutes for the proofs."""
from math import pi, cosh, sinh, cos, acosh, tanh, ceil, log
import numpy as np


def spectrum(B, m):
    # The two row-selecting transfer matrices from C3 have nonnegative entries.
    alpha = 1/cos(B/m)
    beta = np.tan(B/m)
    plus = np.array([[alpha,beta],[0.,0.]])
    minus = np.array([[0.,0.],[beta,alpha]])
    M = np.eye(2)[None]
    for j in range(m):
        nxt = np.zeros((j+2,2,2))
        nxt[1:] += plus @ M
        nxt[:-1] += minus @ M
        M = nxt
    co = np.trace(M,axis1=1,axis2=2)/2
    assert min(co) >= 0 and np.allclose(co,co[::-1])
    assert abs(sum(co)-cosh(m*acosh(alpha)))<1e-7
    return (2*np.arange(m+1)-m)*B/m, co/sum(co)


def response(w, weights, times):
    shape = np.shape(times)
    t = np.asarray(times).ravel()
    ans = np.empty_like(t,dtype=float)
    for j in range(0,len(t),512):
        y = np.cos(t[j:j+512,None]*w)
        ans[j:j+512] = np.sum(y*weights,axis=1)
    return ans.reshape(shape)


def cg(B,m,t):
    x = np.cos(B*t/m)/cos(B/m)
    v = np.cos(m*np.arccos(np.clip(x,-1.,1.)))
    big = np.abs(x)>1
    v[big] = np.sign(x[big])**m*np.cosh(m*np.arccosh(abs(x[big])))
    return v/cosh(m*acosh(1/cos(B/m)))


def weights(B,n):
    co = 2*B*sinh(B)/(B*B+(np.arange(n+1)*pi)**2)
    co[0] *= .5
    return co


def interpolation(B,r):
    a = 1/cosh(B)
    m = ceil(B*(r+1)/pi)
    x,w = spectrum(B,m)
    times = np.linspace(1.,r,251)
    assert np.max(abs(response(x,w,times)-cg(B,m,times))) < 2e-9
    error = response(x,w,[1.])[0]**2
    assert np.max(abs(response(x,w,times)))**2 <= error+1e-9
    N = int(B*np.sqrt(r*r-1)/pi)
    J = 25000
    idx = np.arange(J+1)
    f = (-1.)**idx*cg(B,m,np.sqrt(1+(idx*pi/B)**2))
    A = weights(B,J)
    tail = cosh(B)-A.sum()
    assert abs(A@f-1)<tail+1e-8
    assert tail <= 2*B*sinh(B)/(pi*pi*J)+1e-12
    L = N//2
    deficit = A[:L+1]@(a-f[:L+1])
    assert -1e-10<deficit<400/N**2
    c = (-1.)**idx[:L]*response(x,w,idx[:L]*pi/B)
    i = np.arange(L)
    gram = c[abs(i[:,None]-i)]-a
    rankbound = (np.trace(gram)**2)/(gram**2).sum()
    assert 0.01*N < rankbound <= 2*(m+1)+1
    norm = r*r*(a*a-error)
    limit = pi*pi*B*a*a*tanh(B)/3
    assert abs(norm/limit-1)<.17
    print(f"B={B:g} r={r:4}  levels={m+1:4}  deficit*N^2={deficit*N*N:.5f}"
          f"  trace bound/N={rankbound/N:.5f}  width test={norm/limit:.5f}")


def tail_kernel(B,N):
    # Sum the infinite tail using the elementary cosine series of
    # cosh(B*(1-theta/pi)) on [0,pi]. Only the low-frequency terms are removed.
    x = np.linspace(0.,pi,4097)
    n = np.arange(N+1)
    low = weights(B,N)*(1-np.clip(2*n/N-1,0,1))
    total = cosh(B)-low.sum()
    assert total>0
    K = (np.cosh(B*(1-x/pi))-response(n,low,x))/total
    m = N//16
    v = np.exp(-1/m)
    L = abs((1-v)/(1-v**(m+1))*(1-(v*np.exp(1j*x))**(m+1))/(1-v*np.exp(1j*x)))**2
    compare = 1/(1+(m*x)**2)
    assert max(K-compare)<1e-8 and max(compare-L)<1e-8


def random_writer():
    # The derivative estimate turns this particular sample grid into a
    # certificate for every real time in [1,r], up to arithmetic roundoff.
    B, r, a = 4., 1000., .50
    delta = a-1/cosh(B)
    w,p = spectrum(B,ceil(B*(r+1)/pi))
    J = 1+ceil(4*B*(r-1)/delta)
    draws = ceil(8*log(4*J)/(delta**2))
    rnd = np.random.default_rng(103)
    vals,cts = np.unique(abs(rnd.choice(w,size=draws,p=p)),return_counts=True)
    samples = response(vals,cts/draws,np.linspace(1.,r,J))
    cert = max(abs(samples))+B*(r-1)/(2*(J-1))
    assert cert<a
    print(f"C3 sampled writer: {draws} draws, at most {2*len(vals)} levels,"
          f" amplitude bound={cert:.6f} < {a:g}")


if __name__ == "__main__":
    for B in (1.1,2.4,4.):
        for r in (64,128,256,512):
            interpolation(B,r)
        for N in (32,80,160,320):
            tail_kernel(B,N)
    random_writer()
    print("C1–C7 finite checks passed.")

