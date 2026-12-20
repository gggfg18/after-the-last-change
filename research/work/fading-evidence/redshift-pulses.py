"""D1-D10. Finite algebraic checks for the radiation chapter, no network I/O."""
import math
from statistics import NormalDist
import numpy as np

rng = np.random.default_rng(269389)
# Half-line entropy kernel, contraction and frequency-wise thermofield displacement.
for _ in range(300):
    beta, r, k = np.exp(rng.uniform(-4, 4, size=3))
    m = -beta * math.expm1(-2*math.pi*r/beta)
    assert 0 < m <= min(beta, 2*math.pi*r)*(1+2e-15)
    n = 1/math.expm1(min(beta*k, 600.))
    a, b = math.sqrt(1+n), math.sqrt(n)
    x, y = rng.normal(size=2) + 1j*rng.normal(size=2)
    v = np.array([a*x, -b*np.conjugate(x)])/(1+2*n)
    my = np.array([a*y, b*np.conjugate(y)])
    assert abs(np.vdot(v, my).imag - (np.conjugate(x)*y).imag) < 2e-12
    assert abs(np.vdot(v, v).real - abs(x)**2*math.tanh(beta*k/2)) < 2e-12
# Full-string assignment, even for strongly heterogeneous price and noise.
for _ in range(300):
    w = np.exp(rng.uniform(-9, 9, size=25))
    W = np.sum(w)
    eps = rng.uniform(.001, .25)
    allocated = eps*w/W
    delta = np.exp(rng.uniform(-8, 2, size=len(w)))
    delta *= -math.log1p(-eps) / np.sum(delta)
    assert abs(np.sum(allocated)-eps)<1e-14
    assert w@(-np.log(delta)) >= w@(-np.log(allocated))-W*math.log(4/3)-1e-8
# Direct restricted Gram bound in a periodic Fourier discretisation.
# Smooth bumps have disjoint support. For each choice of beta this tests
# all complex coefficients simultaneously by the largest normalised eigenvalue.
m = 2**15
x = np.arange(m)/m
left = .03
widths = np.array([.01,.016,.054,.002,.4,.083,.009,.1,.2])
samples = []
for width in widths:
    y = (x-left)/width
    h = np.zeros(m)
    mid = (y>0)&(y<1)
    h[mid] = np.exp(4-1/(y[mid]*(1-y[mid])))
    samples.append(h)
    left += width
modes = np.fft.rfft(samples,axis=1)[:,1:]/m
k = 2*np.pi*np.arange(1, modes.shape[1]+1)
E = 2*np.sum(abs(k*modes)**2,axis=1)
eig = []
for beta in [math.inf,.15,.03,.001]:
    t = np.ones_like(k) if math.isinf(beta) else np.tanh(beta*k/2)
    # Real and imaginary portions of <v(f),v(g)> carry weights t and t^2.
    d = np.sqrt(2*k)*modes
    B = ((np.conjugate(d)*t)@d.T).real+1j*((np.conjugate(d)*t**2)@d.T).imag
    prices = np.sqrt(E*np.minimum(widths,beta))
    vals = np.linalg.eigvalsh(B/np.outer(prices,prices))
    assert vals[0] > -1e-10 and vals[-1] <= 8
    eig.append(round(float(vals[-1]),5))
print("D1-D5 thermal, costs and Fourier contraction tests OK", eig)
# Tensor-product minimum-error discrimination dual.
Z = np.eye(1)
inputs = [np.eye(1)]
optimal = 1.
for g in [.1,.45,.9,1.4]:
    c = math.exp(-2*g*g)
    v = np.array([c,math.sqrt(1-c*c)])
    A, B = np.diag([.5,0.]),np.outer(v,v)/2
    ev, U = np.linalg.eigh(A-B)
    Z = np.kron(Z,(A+B+(U*abs(ev))@U.T)/2)
    inputs = [np.kron(q,y) for q in inputs for y in (A,B)]
    optimal *= (1+math.sqrt(1-c*c))/2
assert abs(np.trace(Z)-optimal) < 2e-12
assert min(np.linalg.eigvalsh(Z-d)[0] for d in inputs) > -1e-12
# de Sitter geometry, pulled-back thermal kernel and the supremum in D2.
for h in [.1,1.,3.]:
    for s,t in [(-.7,.5),(.1,.3),(-.01,.05)]:
        u,v = -math.exp(-h*s),-math.exp(-h*t)
        ker = (h*u)*(h*v)/(u-v)**2
        expected = h*h/(4*math.sinh(.5*h*(t-s))**2)
        assert abs(ker/expected-1)<1e-12
        assert abs((v-u)/(-h*u)+math.expm1(-h*(t-s))/h)<1e-12
        grid = np.linspace(u,v,300)
        assert np.max((v-grid)/(-h*grid)) <= (v-u)/(-h*u)+1e-13
# D9 pointer amplitude minimisation.
for _ in range(400):
    V,K,D,z = np.exp(rng.uniform(-5,5,size=4))
    s2 = z/math.sqrt(K*D)
    def cost(r):
        return z*z*(1+r*V)/(4*r*D)+r*K/4
    exact = z*z*V/(4*D)+z*math.sqrt(K/D)/2
    assert abs(cost(s2)/exact-1)<2e-13
    assert cost(.9*s2) > exact and cost(1.1*s2)>exact
# D6 and D9. Unit-variance Gaussian noise may be strongly correlated.
# A fixed floor of independent pointer noise is explicitly included.
for N in [8,32,128]:
    z = np.arange(1.,N+1)**(-.5)
    unit = np.ones(N)
    cov = .4*np.eye(N)+.6*np.outer(unit,unit)
    upper = .5*np.dot(np.diag(np.linalg.inv(cov)), z*z)
    p = np.array([NormalDist().cdf(b) for b in z])
    lower = np.sum(math.log(2)+p*np.log(p)+(1-p)*np.log1p(-p))
    assert 0 < lower <= upper <= 1.25*np.dot(z,z)+1e-10
    print("D6-D9 bits, minimal sign-information bound (nats), full Gaussian upper",
          N,round(float(lower),6),round(float(upper),6))
# D10. Tail witnesses for a fixed sign schedule: the mean shift stays
# normalised to 1, while the upper bound on vacuum variance decreases.
for N in [10,100,1000,10000]:
    h = np.arange(1.,N+1)**(-.25)
    signs = rng.choice([-1.,1.],N)
    coefs = h*signs/np.dot(h,h)
    assert abs(coefs@(h*signs)-1)<1e-12
    assert abs((coefs@coefs)*np.dot(h,h)-1)<1e-12
print("D10 fixed-stream normality witnesses checked.")
