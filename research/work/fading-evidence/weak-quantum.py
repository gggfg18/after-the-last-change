"""Reproduce B. Natural energy is measured in units of the gap.
Run python -B -W error weak-quantum.py. No network or local data required.
"""
from itertools import product
from fractions import Fraction
from math import sqrt, pi, e, exp, log
import numpy as np
from scipy.integrate import quad
from scipy.optimize import minimize_scalar, brentq

rng = np.random.default_rng(412685)
def cap(u, lam):
    """Mean width for the axisymmetric normal. Integrate the original cap."""
    z0 = 1-2*u
    def support(z, rho):
        q = np.hypot(z, rho)
        if z >= z0*q:
            return q
        return z0*z+sqrt(1-z0*z0)*rho
    def integrand(t):
        z = sqrt(lam)*t
        r = sqrt(0.5*(1-lam)*(1-t*t))
        return 0.5*(support(z, r)+support(-z, r))
    points = None
    if 0 < lam < 1:
        z2 = z0*z0
        points = [sqrt(z2*(1-lam)/(2*lam*(1-z2)+z2*(1-lam)))]
    return 2*sqrt(2/pi)*quad(integrand, 0, 1, points=points, epsabs=1e-10)[0]

def static(u):
    opt = minimize_scalar(lambda x: -cap(u, x), bounds=(0, 1), method="bounded",
                          options={"xatol": 1e-10})
    return max((cap(u, x), x) for x in [0., opt.x, 1.])

def online(u):
    bound = 2-1/e
    s = min(-2*log(1-2*u), bound) if u < 0.5 else bound
    b = brentq(lambda b: 1-b-exp(b-s), 0, 1)
    a = s-b
    return sqrt(b*exp(-b)+a*exp(-s)), b, a

def overall_cost(u):
    # B14. Substitute tau=x^2 in the Gaussian Laplace formula.
    def by_cov(v):
        def dual(q):
            def integrand(x):
                tau=x*x
                logmgf = (-tau*q*q/(1+2*v*tau)-np.log1p((1-v)*tau)
                          -0.5*np.log1p(2*v*tau))
                return -np.expm1(logmgf)/(sqrt(pi)*tau)
            return quad(integrand,0,np.inf,epsabs=1e-10)[0]-(1-2*u)*q
        if u >= .5:
            return dual(0)
        return minimize_scalar(dual,bounds=(0,1/(2*u)),method="bounded").fun
    optimum = minimize_scalar(lambda v:-by_cov(v),bounds=(0,1/3),method="bounded")
    return max(by_cov(0),by_cov(1/3),-optimum.fun)

def split_bound(delta, w):
    """Max over the 2^n possible assignments to axes."""
    n = len(delta)
    words = np.arange(2**n)
    ret = np.zeros(len(words))
    loss = np.ones((len(words), 2))
    pre = np.cumprod(np.r_[1., 1-delta])
    for i in reversed(range(n)):
        ident = (words >> i) & 1
        ret += w[i]*pre[i]*delta[i]*loss[words, ident]
        loss[words, ident] *= 1-delta[i]
    return np.max(ret)

def rotate(v, angle):
    x, y, z = v/np.linalg.norm(v)
    skew = np.array([[0.,-z,y],[z,0.,-x],[-y,x,0.]])
    return np.eye(3)+np.sin(angle)*skew+(1-np.cos(angle))*(skew@skew)

def test_axes():
    """Bloch trajectories, arbitrary noncommuting rotations, arbitrary weights."""
    for k in range(200):
        n = 3+k%6
        mu = np.array([0.,0.,1.])
        corr = np.zeros((3, n))
        delta = np.empty(n)
        w = rng.uniform(size=n)
        v = rng.normal(size=(n,2,3))
        for i in range(n):
            a, b = (rotate(j,rng.uniform(-pi,pi)) for j in v[i])
            A, B = (a+b)/2, (a-b)/2
            corr = A@corr
            corr[:, i] = B@mu
            mu1 = A@mu
            delta[i] = np.dot(corr[:, i],corr[:, i])/np.dot(mu,mu)
            mu = mu1
        assert np.sum(corr**2@w) <= split_bound(delta,w)+1e-12

def test_phases():
    for n in range(1,10):
        t = rng.uniform(size=n)
        t /= np.linalg.norm(t)
        alpha = np.arctan(t*1.4)
        signs = np.array(list(product([-1,1], repeat=n)))
        actual = signs.T@np.sin(signs@alpha)/len(signs)
        assert np.max(abs(actual-1.4*t*np.prod(np.cos(alpha)))) < 5e-13
    for n in (2,10,100,10000):
        assert abs((1-1/n)**((n-1)/2)-exp(-0.5)) < 1/n

def test_construct(u):
    c,b,a = online(u)
    n = 60001
    t2 = np.linspace(1.,2.,n)
    t2 /= t2.sum()
    split = np.searchsorted(np.cumsum(t2), b*exp(-b)/c**2)+1
    p, ratios = 1., []
    for dt,s in [(t2[:split],b),(t2[split:],a)]:
        lam = s*dt/dt.sum()
        q = 1/(1+lam)
        p *= q.prod()
        ratios.append(sqrt(p*s/dt.sum()))
    assert (1-sqrt(p))/2 <= u+1e-11
    assert max(abs(k-c) for k in ratios) < 5e-4

def test_classical():
    # Exhaust deterministic maps. Retain the largest D for each signed mean.
    states = {Fraction(1):Fraction(0)}
    maps = [(1,0),(-1,0),(0,1),(0,-1)]
    for n in range(1,10):
        nxt = {}
        for m,d in states.items():
            for (a,b),(c,f) in product(maps,repeat=2):
                out1 = a*m+b
                out2 = c*m+f
                vel = abs(out1-out2)/2
                score = d*abs(a+c)/2+vel
                mean = (out1+out2)/2
                assert score <= Fraction(4,3)
                assert score+abs(mean) <= Fraction(5,3)
                nxt[mean] = max(nxt.get(mean, 0), score)
        states = nxt
    # Check the private-randomness potential for 10,000 stochastic maps.
    a,c,m = rng.uniform(-1,1,(3,10000))
    b,f = (1-np.abs(np.array([a,c])))*rng.uniform(-1,1,(2,10000))
    sign = np.where(a+c >= 0,1,-1)
    A = np.abs(a+c)/2
    B = sign*(b+f)/2
    gain = np.abs((a-c)*m+b-f)/2
    d = 1-A
    diff = 1-0.5*(A*m+B)**2-A*(1-0.5*m**2)
    assert np.min(diff) > -1e-12
    assert np.max(gain-d+m*B) <= 1e-12
    assert np.max(gain-diff-1.5*d*d) <= 1e-12
    print("nine writes, largest deterministic sum:", max(states.values()))

if __name__ == "__main__":
    print("u    B3(each) B2(each) B8(each) B10(input-mean) B14(input-mean)")
    for u in [0.01,0.1,0.25,0.5,0.6,0.75,0.9,1.0]:
        val,lam = static(u)
        R = 2*sqrt(u*(1-u)) if u < 0.5 else 1.
        if u <= 0.5:
            assert abs(val-R*sqrt(pi)/2) < 1e-8
        if u == 1.:
            assert abs(val-2*sqrt(2/(3*pi))) < 1e-8
            assert abs(lam-1/3) < 1e-6
        avg = overall_cost(u)
        assert max(val,online(u)[0])-1.e-8 <= avg <= R+1.e-8
        if u>=0.5:
            assert abs(avg-2*sqrt(2/(3*pi))) < 1e-8
        print(f"{u:4.2f} {val:.7f} {R*sqrt(2/pi):.7f} {R/sqrt(e):.7f} {online(u)[0]:.7f} {avg:.7f}")
        test_construct(u)
    test_phases()
    test_axes()
    test_classical()
    print("B OK. 200 rotation sequences; 8 diffuse profiles; 10000 stochastic transitions.")
