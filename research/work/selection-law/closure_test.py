"""B2–B6. Finite checks of the height construction, never used as a limit proof."""
import math
import numpy as np

def quadrature(n):
    pts, weights = np.polynomial.legendre.leggauss(n)
    return (pts + 1) / 2, weights / 2

def endpoint(n):
    z, w = quadrature(n)
    s = np.sin((math.pi / 2) * z)
    return math.pi * np.sum(w / np.sqrt(3 - s*s - s**4))

b = endpoint(96)
assert abs(b - endpoint(48)) < 1e-12
assert .18 * b < 1
nodes, weights = quadrature(128)

def step(x):
    """Flat cutoff on 0..1, along with its derivative."""
    out = np.zeros_like(x)
    d = np.zeros_like(x)
    ix = (x > 0) & (x < 1)
    z = x[ix]
    f = -1/z + 1/(1-z)
    g = np.exp(-np.abs(f))
    out[ix] = np.where(f >= 0, 1/(1+g), g/(1+g))
    d[ix] = (1/z**2 + 1/(1-z)**2) * g/(1+g)**2
    out[x >= 1] = 1
    return out, d

def reference(t):
    return b * np.exp(-1/t)

def patched_integral(t, delta):
    """Integral of chi_delta V_t, split at both ends of the transition."""
    span = np.clip(t-delta, 0, delta)
    z = span[:, None] * nodes
    u = z + delta
    integral = span * np.sum(step(z/delta)[0] * reference(u) / u**2 * weights, axis=1)
    integral += np.where(t > 2*delta, reference(t) - reference(2*delta), 0)
    return integral

end = 3.
count = 0
worst = 0.
for q0, q1 in [(0., 0.), (.45, .18)]:
    z = np.linspace(-1, 1, 27)[None, :]
    q = q0 + q1*z
    errors = []
    for j in range(3, 7):
        delta = 2.**(-j)
        eps = delta
        t = np.unique(np.r_[np.linspace(delta/2, 2*delta, 91), np.linspace(2*delta, end+2, 384)])
        H = patched_integral(t, delta)[:, None]
        t = t[:, None]
        V = reference(t)
        Vt = V / t**2
        a = (1-eps)*(1-q)
        slope = step((t-delta)/delta)[0]
        W = V - a * H
        Wt = (1-a*slope)*Vt
        Wz = (1-eps)*q1*H
        assert np.max(np.abs(W - (1-a)*V)) <= 1.0001*reference(2*delta)
        w = (reference(end+1) + b)/2
        Z = b - (b-w)*np.exp(-np.maximum(t-end, 0))
        chi, dchi = step(t-end)
        U = (1-chi)*W + chi*Z
        Ut = (1-chi)*Wt + chi*(b-Z) + dchi*(Z-W)
        Uz = (1-chi)*Wz
        assert np.all((0 < U) & (U < b))
        assert np.all(Ut > 0)
        assert np.max(np.abs(Uz) * np.sqrt(1-z*z)) < 1
        f = 1 / np.log(b/U)
        ft = f**2 * Ut/U
        fz = f**2 * Uz/U
        assert np.all(ft > 0)
        assert np.max(abs(f-t)*(t <= delta)) < 1e-13
        A = reference(f)
        for y, y_ref in [(A,U),(A/f**2*ft,Ut),(A/f**2*fz,Uz)]:
            worst = max(worst, np.max(np.abs(y-y_ref)))
        errors.append(float(np.max(np.abs(U-q*V)*(t <= end))))
        count += U.size
    assert all(a > b1 for a,b1 in zip(errors, errors[1:]))
    print("B2 initial splice errors before late tail, q0 =", q0, [round(x, 6) for x in errors])
assert worst < 1.e-12
print("B2–4 checked heights, spatial slopes, inverse and derivative pullbacks:", count, "max residual", worst)
j = np.arange(1.,10001.)
for M in (.01, 1., 800.):
    a = 6*M/math.pi**2
    d = a/j**2
    tail = M - np.sum(d)
    assert a/(j.size+1) < tail < a/j.size
    assert np.allclose(np.sqrt(d), math.sqrt(a)/j, rtol=1e-14, atol=0)
print("B6 checked three pulse sums against integral bounds and square-root identity")
