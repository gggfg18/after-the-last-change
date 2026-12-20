"""Independent checks of G: intrinsic markers, weighted variation, splice and null currents."""
from itertools import product

import numpy as np
from scipy.integrate import quad


def sign(indices):
    if len(set(indices)) != len(indices):
        return 0
    return (-1)**sum(x > y for j, x in enumerate(indices) for y in indices[j+1:])


def check_pointwise():
    # Rank three in an adapted frame. Check on all symmetric delta B basis
    # matrices and all sixteen delta_2 e basis directions, including delta e^0.
    indices = range(4)
    e = np.eye(4, dtype=int)
    e[0, 0] = 0
    eps = np.array([sign(a) for a in product(indices, repeat=4)]).reshape((4,)*4)
    exterior = np.array([eps[:, :, :, a] for a in indices])
    ei = np.einsum('ijkl,ja,kb,lc,mabc->im', eps, e, e, e, exterior)
    assert not np.any(ei[1:]) and np.any(ei[0])
    basis = []
    for i in range(3):
        for j in range(i, 3):
            b = np.zeros((3, 3), dtype=int)
            b[i, j] = b[j, i] = 1
            basis.append(b)
    torsion = []
    for b in basis:
        dw = np.zeros((4, 4, 4), dtype=int)
        dw[1:, 1:, 1:] = np.einsum('ijk,kl->ijl', eps[0, 1:, 1:, 1:], b)
        de = np.einsum('ija,jb->iab', dw, e)
        torsion.append((de - de.transpose(0, 2, 1)).reshape(-1))
        # Leave i,a free to test every variation of e simultaneously.
        current = np.einsum('ijkl,jb,klc,mabc->iam', eps, e, dw, exterior)
        assert not np.any(current)
    assert np.linalg.matrix_rank(torsion) == 6
    print('G1,G7: torsion rank 6, hidden current vanishes on 6 x 16 basis pairs, E_i = 0')


def mode(b, alpha):
    return b*np.diag([1., 2., 3.]), b*np.sqrt(22.)*np.array([np.cos(alpha), 0., np.sin(alpha)])


def check_constraint(b, v):
    assert np.allclose(b, b.T)
    assert abs(np.trace(b)**2 - np.trace(b@b) - v@v) < 1e-11


def rel(b, v):
    s = np.trace(b)
    return np.array([s, v@v, v@b@v/(s*(v@v))])


def check_invariance():
    rng = np.random.default_rng(8734)
    for _ in range(50):
        b, v = mode(rng.uniform(.01, 1.), rng.uniform(-10., 10.))
        q, _ = np.linalg.qr(rng.normal(size=(3, 3)))
        q[:, 0] *= np.sign(np.linalg.det(q))
        check_constraint(q@b@q.T, q@v)
        assert np.max(abs(rel(q@b@q.T, q@v) - rel(b, v))) < 1e-12
    values = [rel(*mode(.25, a)) for a in (0., np.pi/2)]
    assert np.allclose(values, [[1.5, 22./16, 1./6], [1.5, 22./16, .5]])
    print('G2: markers at equal S,M:', values)


def check_length():
    # Integrate along three arcs after a nonlinear reparameterization.
    amp = .25
    for weight, turns in product((.25, 1., 7.), (0, 2)):
        angle = .5*np.pi + turns*2*np.pi
        def speed(r, segment):
            u = r*r*(3.-2.*r)
            du = 6.*r*(1.-r)
            if segment == 0:
                db, dv = mode(amp*du, 0.)
            elif segment == 1:
                db = np.zeros((3, 3))
                dv = mode(amp*angle*du, angle*u + .5*np.pi)[1]
            else:
                db, dv = mode(-amp*du, angle)
            return np.sqrt(np.sum(db*db) + weight*(dv@dv))
        total = sum(quad(speed, 0., 1., args=(j,), epsabs=1e-11)[0] for j in range(3))
        expected = amp*(2.*np.sqrt(14.+22.*weight)+angle*np.sqrt(22.*weight))
        assert abs(total-expected) < 1e-11
    print('G3: weighted variations match on 3 weights and 2 winding numbers')


def smooth(x):
    if x <= 0.:
        return 0.
    if x >= 1.:
        return 1.
    return 1./(1.+np.exp(np.clip(1./x-1./(1.-x), -700., 700.)))


def check_splice():
    choices = set()
    for early, late in product((0., .5*np.pi), repeat=2):
        old = mode(.25, late)
        new = mode(.25, early)
        pair = []
        for t in np.linspace(0., 3., 241):
            zeta, xi = smooth(2.5-t), smooth(1.-t)
            assert xi*(1.-zeta) == 0.
            b, v = ((1.-zeta)*o + xi*n for o, n in zip(old, new))
            check_constraint(b, v)
            if t in (0., 3.):
                pair.append(round(6.*rel(b, v)[2]))
        choices.add(tuple(pair))
    assert choices == set(product((1, 3), repeat=2))
    # A naive affine interpolation would leave the cone.
    b, v = mode(.25, 0.)
    w = mode(.25, .5*np.pi)[1]
    mid = (v+w)/2.
    assert np.trace(b)**2 - np.trace(b@b) - mid@mid > .6
    print('G5,G6: four independent early/late assignments; convex mixing fails')


if __name__ == '__main__':
    check_pointwise()
    check_invariance()
    check_length()
    check_splice()
