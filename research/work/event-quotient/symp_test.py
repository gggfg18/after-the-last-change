"""Finite checks for D2-7. No numerical step establishes maximality or smoothness."""
import numpy as np
from scipy.integrate import solve_ivp


def ramp(t):
    """A finite grid never evaluates a formula at a pole."""
    t = np.clip(t, 0., 1.)
    def flat(x):
        return np.where(x > 0, np.exp(-1 / np.maximum(x, 1e-10)), 0.)
    a, b = flat(t), flat(1 - t)
    return a / (a + b)


def section_paths():
    t = np.linspace(0., 8., 1001)[:, None]
    z = np.linspace(-1., 1., 23)[None, :]
    def rise(x):
        return np.maximum(x, 0.) * np.exp(-np.maximum(x, 1e-5)**-2)
    x, y = rise(t), rise(t - 2.)
    s1 = x + .15*z*x/(1+x)
    s2 = y - .12*z*y/(1+y)
    ds1, ds2 = .15*x/(1+x), -.12*y/(1+y)
    U = 12 + t
    r, chi = ramp(t-5), ramp(2*t-1)
    S = (1-chi)*(s1 + x) + chi*U
    for s, ds in [(s1,ds1), (s2,ds2)]:
        for w in np.linspace(0,1,41):
            h = (1-w)*((1-r)*s + r*U) + w*S
            dz = ((1-w)*(1-r)*ds + w*(1-chi)*ds1)
            assert np.min(np.diff(h, axis=0)) > -1e-12
            assert np.max(np.abs(dz) * np.sqrt(1 - z*z)) < .3
            assert np.max(abs(h[750:] - U[750:])) < 1e-12
    for q in [2.4,3.,3.6]:
        a = np.linspace(.4,.8,30)
        g = a*np.exp(-a**-q)
        dh = g * a**-q * np.log(a)
        dt = (1 + q*a**-q)*np.exp(-a**-q)
        np.testing.assert_allclose(dh/dt, a*np.log(a)/(q+a**q))
    old = np.zeros_like(t)
    for step in [1.,.5,.25,.125,.0625]:
        T = 1/step
        moved = (1-ramp(t-T))*np.sin(t)
        new = old + (U-old)*ramp(t-T-2)
        assert np.max(abs(new*moved)) == 0.
        assert np.all(new[t<=T] == old[t<=T])
    print("D2-6: two tilted joins, 41 weights, 3 exponents, 5 moving cutoffs")


def geometry(u):
    a2 = np.exp(2*u)
    return 2*(a2*a2-(np.roll(a2,1,axis=0)-np.roll(a2,-1,axis=0))**2)/np.prod(a2,axis=0)


def complete(x, sign):
    u,H = x[:3],x[3:6]
    P = sign*np.sqrt(geometry(u).sum(axis=0) + H.sum(axis=0)**2 - (H*H).sum(axis=0)-2)
    return np.concatenate([x, P[None,:]],axis=0)


def flow(_,y):
    y = y.reshape(8,7)
    u,H,P = y[:3],y[3:6],y[7:8]
    theta = H.sum(axis=0)
    return np.concatenate([H, 1-geometry(u)-theta*H, P, -theta*P]).ravel()


def pair(y):
    """Use complex-step derivatives of the original wedge factors on a slice."""
    z = y[:,0].real
    D = np.exp(y[:3].sum(axis=0))
    area = D[None,:]/np.exp(y[:3])
    boost = np.exp(y[:3])*y[3:6]
    charge = D*y[7]
    left = np.concatenate([area, charge[None,:]])
    right = np.concatenate([boost, y[6:7]])
    m = (left.imag/STEP).T @ (right.imag/STEP)
    return m-m.T, z


STEP = 1e-24


def homogeneous():
    rng = np.random.default_rng(3507)
    worst = 0.
    for A in [1.48,1.53,1.6,1.69]:
        for sign in [-1,1]:
            d = rng.normal(size=3)*.0001
            x = np.zeros(7)
            x[:3] = np.log(A) + d - d.mean()
            v = complete(x[:,None]+1j*STEP*np.eye(7), sign)
            W, Y = pair(v)
            P = Y[7]
            r = geometry(Y[:3])
            D = np.exp(Y[:3].sum())
            target = np.zeros((7,7))
            target[:3,3:6] = 1. - np.eye(3)
            target[:3,6] = P-r/P
            target -= target.T.copy()
            np.testing.assert_allclose(W/D,target,atol=2e-13)
            assert np.linalg.matrix_rank(W,tol=1e-9)==6
            sub = [0,1,2,6]
            assert np.linalg.matrix_rank(W[np.ix_(sub,sub)],tol=1e-9)==2
            generator = np.r_[np.zeros(3), 1-r, P]
            np.testing.assert_allclose(W @ generator,0.,atol=2e-13)
            for end in [2.,-2.]:
                s = solve_ivp(flow,(0,end),v.ravel(),method="DOP853",
                              atol=1e-13,rtol=2e-13,t_eval=np.linspace(0,end,21))
                assert s.success
                for row in s.y.T:
                    M, Z = pair(row.reshape(8,7))
                    worst = max(worst, np.max(abs(M-W)))
                    H = Z[3:6]
                    err = geometry(Z[:3]).sum()+H.sum()**2-(H*H).sum()-2-Z[7]**2
                    assert abs(err)<2e-10
    assert worst<1e-8
    print("D7: 8 signed backgrounds, seven exact initial tangents, ranks 2 and 6,")
    print("    16 half-orbits x 21 slices, max absolute pairing drift below 1e-8")


if __name__=="__main__":
    section_paths()
    homogeneous()
