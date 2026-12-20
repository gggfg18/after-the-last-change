"""D1-D8: independent local balance and finite-dimensional checks; no PDE claims."""
from fractions import Fraction as Q
from math import exp, expm1
import numpy as np
from scipy.integrate import quad
from scipy.linalg import expm

def close(x, y, tol=2e-12):
    assert np.max(np.abs(np.asarray(x) - y)) < tol

rng = np.random.default_rng(2704)
alpha = 0.25
for _ in range(240):
    # Exact chain rules at a local orthonormal frame, with arbitrary first jets.
    n, r = rng.uniform(.8, 2, 2)
    beta = n**(-2/3)
    T = rng.uniform(.2, .99)*n*beta/alpha
    x, divj, gradT = rng.normal(size=(3, 3))
    E, j, gradx = rng.normal(size=(3, 3, 3))
    theta, DT, Dz, z, Qz = rng.normal(size=5)
    Dx = -divj/n
    Dj = (E-alpha*T*gradx-r*j)/beta-theta*j
    j2 = np.sum(j*j)
    R = beta*j2/2
    DR = 2*theta*R/3+beta*np.sum(j*Dj)
    work = np.sum(j*E)
    heat = work-DR-4*theta*R/3
    close(heat, r*j2+alpha*T*np.sum(j*gradx))
    reaction = (2*z-3*Qz/(4*n*T))*Dz
    Dsigma = heat/(n*T)-reaction-alpha*x@Dx
    divxj = x@divj+np.sum(j*gradx)
    close(n*Dsigma-alpha*divxj, r*j2/T-n*reaction)
    Z = alpha*n*T*(x@x)/2
    DZ = Z*(DT/T-theta)+alpha*n*T*(x@Dx)
    space = alpha*T*(x@j)
    assert np.linalg.norm(space) <= R+Z
    # Common metric deformation term cancels on the two sides of D5.
    divY = -work+DR+DZ+theta*(R+Z)+alpha*T*divxj+space@gradT/T
    close(divY, -theta*R/3-r*j2+Z*DT/T+space@gradT/T)
print("D1-D4: 240 charged local states, work, entropy, causal flux and divergence checked")

for _ in range(180):
    # Given fields and enthalpy, solve W gamma^2 v = -Poynting.
    W, T = rng.uniform(1., 2., 2)
    electric, magnetic = rng.normal(size=(2, 3, 3))
    flow = np.cross(electric, magnetic).sum(axis=0)
    v = -2*flow/(W+np.sqrt(W**2+4*(flow@flow)))
    gamma = (1-v@v)**(-.5)
    close(flow+W*gamma**2*v, np.zeros(3))
    gradx = gamma*(electric+np.cross(v, magnetic))/(alpha*T)
    lhs = np.sum(electric*gradx)
    close(lhs, gamma*(np.sum(electric**2)+W*gamma**2*(v@v))/(alpha*T))
    assert lhs > 0.
print("D5: 180 tilted fluids, momentum constraint and integrated Gauss sign checked locally")

def kernel(L):
    chi = -expm1(1-1/(11-L)) if L < 11 else 1.
    return exp(exp(-L*L))*(-expm1(10-L))**2/(L*L*chi)

I = sum(quad(kernel, p, q, epsabs=2e-13)[0]
        for p, q in ((10, 11), (11, np.inf)))
k = .01
cap = 1.5*k*k*exp(2*1.2)
assert 0 < I < .2 and cap < .25
for _ in range(120):
    b, a = rng.uniform(.6, 1.5), rng.uniform(0., 1.)
    H, D, M, K = rng.normal(size=4)
    # Convert D6 back to orthonormal proper-time equations.
    vel = np.array([2*M-K, -2*D, D-a*K])
    amp = np.array([D, M, K])
    power = np.array([2, 2, 3])
    E, B, j = amp/b**power
    Es, Bs, js = vel/b**(power+1)-H*power*amp/b**power
    close(Es+2*H*E, 2*B/b-j)
    close(Bs+2*H*B, -2*E/b)
    close(b*b*(js+3*H*j)+b*a*j, E)
    close(-3*(amp@vel)/b**5, 3*b*a*j*j)
print(f"D6-D7: 120 conformal balance checks; past integral {I:.10g}, global bound {cap:.10g}")

A = np.array([[0, 2, -1], [-2, 0, 0], [1, 0, -1]], dtype=int)
w = np.array([0, 0, 1], dtype=int)
assert np.array_equal(A+A.T, np.diag([0, 0, -2]))
assert np.array_equal(A@w, [-1, 0, -1])
assert np.array_equal(A@A@w, [1, 2, 0])
basis = np.column_stack([w, A@w, A@A@w])
assert basis[:, 0]@np.cross(basis[:, 1], basis[:, 2]) == -2
assert not (A@A@A+A@A+5*A+4*np.eye(3, dtype=int)).any()
q = Q(-1, 3)
assert q**3+q*q+5*q+4 == Q(65, 27)
assert np.max(np.linalg.eigvals(A).real) < 0.
x0 = expm(-A)@(k*w)
close(expm(A)@x0, k*w)
def state(t):
    return expm(t*A)@x0
def energy(t):
    x = state(t)
    return 1.5*(x@x)
for t in (0., .99, 1.01, 2., 6.):
    assert np.linalg.norm(state(t)[:2]) > 1e-6
    assert 0 < energy(t) < cap
for u,v in ((0., 1.), (1., 12.), (0., 40.)):
    gain = quad(lambda t: 3*state(t)[2]**2, u, v, epsabs=1e-14)[0]
    close(energy(u)-energy(v), gain)
    assert energy(u) > energy(v)
print("D8: cyclic basis, characteristic polynomial, unique node, integrated heat; x(0) =", x0)
