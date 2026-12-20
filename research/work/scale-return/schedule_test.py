"""Single uniform quantile for the positive KP04 branch, stop s=0.

This checks a programmed path distribution and its reversible three-bit
gates.  It does not derive the program or a clock from those three bits.
"""
from math import exp, expm1, log, log1p, sqrt

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq


LO, HI = 0.75, 1.25


def gate(w):
    if not LO < w < HI:
        return 0.
    return exp(w - HI + 1 - 1 / (1 - 16 * (w - 1)**2))


def integrate(fn, lo, hi):
    return quad(fn, lo, hi, epsabs=8e-14, epsrel=5e-14)[0]


def convolution(w):
    if w >= HI:
        return 0., 0.
    return tuple(integrate(lambda v: (v-w)**j * exp(w-v) * gate(v),
                           max(w, LO), HI) for j in (0, 1))


def z(w):
    return sqrt(-expm1(-2*w))


def x_off(u):
    return -0.5 * log1p(-u*u)


def seconds(w):
    """Proper date s(w) with T=0. Use two charts to avoid endpoint loss."""
    if w <= 0:
        return 0.
    ell = 1 - log(-expm1(-2 * min(w, LO)))
    val = integrate(lambda p: -0.5/expm1(1-1/p), 0, 1/ell)
    if w > LO:
        def slope(t):
            q = -expm1(-2*t)
            return 1 / (q * (1-log(q))**2)
        val += integrate(slope, LO, w)
    return -val


def close(x, y, tol=2e-11):
    np.testing.assert_allclose(x, y, atol=tol, rtol=0)


# Independent inversion: integrate dy/dw=y-B and dr/dw=r-y, then compare
# against the two convolution formulas used for the target probabilities.
a, a_copy = convolution(0.)
close(a, a_copy)
sol = solve_ivp(lambda w, v: (v[0]-gate(w), v[1]-v[0]), (HI, LO),
                (0., 0.), method="DOP853", dense_output=True,
                max_step=.003, rtol=2e-13, atol=5e-15)
assert sol.success
close(sol.y[:, -1], [a*exp(LO), (1-LO)*a*exp(LO)])


def yr(w):
    if w >= HI:
        return 0., 0.
    if w <= LO:
        return a*exp(w), (1-w)*a*exp(w)
    return tuple(sol.sol(w))


peak_w = brentq(lambda w: yr(w)[0]-gate(w), LO, 1., xtol=1e-14)
peak = yr(peak_w)[0]


def check_profiles():
    close([seconds(HI), seconds(LO), a],
          [-1.109523463081357, -.670293704532045, .086445682927640])
    assert 0 < a < peak < exp(HI)*a < .5 < z(LO)
    for w in np.linspace(0, 1.3, 137):
        close(yr(w), convolution(w))
    grid = np.linspace(HI, 0., 4097)
    y, r = np.array([yr(w) for w in grid]).T
    assert np.min(np.diff(r)) > -1e-13
    assert np.min(y-r) > -1e-13
    assert np.min(np.diff(y[grid >= peak_w])) > -1e-13
    assert np.max(np.diff(y[grid <= peak_w])) < 1e-13
    assert seconds(HI) < seconds(peak_w) < seconds(LO) < 0.
    close(convolution(peak_w)[0], gate(peak_w))
    print("KP04 dates: open %.10f peak %.10f close %.10f stop 0" %
          (seconds(HI), seconds(peak_w), seconds(LO)))
    print("a=%.10f peak=%.10f w_peak=%.10f X_at_peak=%.10f" %
          (a, peak, peak_w, z(peak_w)))


# Encode |X,Y,R> as 4*X+2*Y+R. Each column of a permutation has a single
# nonzero entry. These are complete permutations on all 8 basis states.
labels = np.arange(8)
permutations = {
    "Xoff": labels ^ 4,
    "Yon": labels ^ ((labels & 4) >> 1),    # CNOT X -> Y
    "Yoff": labels ^ 2,
    "Ron": labels ^ ((labels & 2) >> 1),    # CNOT Y -> R
}
bit_table = ((labels[:, None] >> np.array([2, 1, 0])) & 1)
for op in permutations.values():
    assert np.array_equal(op[op], labels)
for i in range(8):
    # Copy never consults X and is the identity on an empty Y.
    assert permutations["Ron"][i ^ 4] == (permutations["Ron"][i] ^ 4)
    if not (i & 2):
        assert permutations["Ron"][i] == i


def schedule(u):
    """Return the gated path; larger w is earlier. U is uniform on (0,1)."""
    assert 0 < u < 1
    off = x_off(u)
    events = {"Xoff": off}
    if u < peak:
        on = brentq(lambda w: yr(w)[0]-u, peak_w, HI, xtol=1e-14)
        assert on > off and z(on) > u
        events["Yon"] = on
        if u < a:
            copy = brentq(lambda w: yr(w)[1]-u, 0., on, xtol=1e-14)
            assert 0. < copy < on
            assert yr(copy)[0] > u
            events["Ron"] = copy
        else:
            # At the null quantile U=a, Y switches off at s=0 itself.
            end = brentq(lambda w: yr(w)[0]-u, 0., peak_w, xtol=1e-14)
            assert end < on
            events["Yoff"] = end
    assert ("Ron" in events) == (u < a)
    if u >= peak:
        assert set(events) == {"Xoff"}
    state = 4
    path = []
    for name, w in sorted(events.items(), key=lambda item: -item[1]):
        if name == "Yon":
            assert state == 4
        if name == "Ron":
            assert state & 2 and not state & 1
        if name == "Yoff":
            assert state & 2 and not state & 1
        state = int(permutations[name][state])
        path.append((name, w, state))
    assert state == (3 if u < a else 0)
    return path


def check_order():
    # X can be erased before *or* after the copying gate. The Y-only
    # gate works in either case. Both exceptional crossing regions are
    # tested directly, even if a coarse quantile grid misses one.
    ux_r = brentq(lambda u: yr(x_off(u))[1]-u, a/2, a, xtol=1e-14)
    ux_y = brentq(lambda u: yr(x_off(u))[0]-u, a, peak, xtol=1e-14)
    assert 0 < ux_r < a < ux_y < peak < 1
    cases = [
        (ux_r/2, ("Yon", "Ron", "Xoff")),
        ((ux_r+a)/2, ("Yon", "Xoff", "Ron")),
        (a, ("Yon", "Xoff", "Yoff")),
        ((a+ux_y)/2, ("Yon", "Xoff", "Yoff")),
        ((ux_y+peak)/2, ("Yon", "Yoff", "Xoff")),
        (peak, ("Xoff",)),
        (.999, ("Xoff",)),
    ]
    for u, names in cases:
        path = schedule(u)
        assert tuple(e[0] for e in path) == names
        times = [seconds(e[1]) for e in path]
        assert np.all(np.diff(times) > 0.)
        assert times[-1] <= 0
    print("Order switches U=%.10f and %.10f. All five orders checked." %
          (ux_r, ux_y))


def check_mixture():
    n = 8192
    # Grid fixed before choosing any observation date or target probabilities.
    quantiles = (np.arange(n)+.5)/n
    paths = [schedule(u) for u in quantiles]
    w_obs = np.unique(np.r_[np.linspace(0., 1.4, 211), 2., 4., 7.,
                            peak_w, LO, HI, x_off(a)])
    forecast = np.zeros((len(w_obs), 8), dtype=np.int64)
    rows = np.arange(len(w_obs))
    seen = set()
    for u, path in zip(quantiles, paths):
        state = np.full(len(w_obs), 4, dtype=int)
        for name, w, next_state in path:
            # Strict U < value. At an upward crossing take the old bit.
            active = w_obs < w if name in ("Yon","Ron") else w_obs <= w
            state[active] = next_state
        forecast[rows, state] += 1
        seen.add(tuple(e[0] for e in path))
    assert np.all(forecast.sum(axis=1) == n)
    assert forecast[0, 3] == round(n*a)
    assert forecast[-1, 4] == n
    assert len(seen) >= 4
    targets = np.array([[z(w), *convolution(w)] for w in w_obs])
    prediction = (forecast @ bit_table)/n
    close(prediction, targets, .5/n + 2.e-12)
    # Also compare complete joint distributions using nested U-intervals.
    # Cut points and interval lengths are exact on the target side.
    for row, probs in enumerate(targets):
        boundaries = np.sort(np.r_[0., probs, 1.])
        expected = np.zeros(8)
        for lo, hi in zip(boundaries[:-1], boundaries[1:]):
            bits = (lo+hi)/2 < probs
            expected[int(bits @ [4,2,1])] += hi-lo
        close(forecast[row]/n, expected, 1./n+2e-12)
    print("U=%d dates=%d. Max XYR marginal error %.8f <= %.8f; joint law checked." %
          (n, len(w_obs), abs(prediction-targets).max(), .5/n))


if __name__ == "__main__":
    check_profiles()
    check_order()
    check_mixture()
