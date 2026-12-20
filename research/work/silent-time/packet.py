"""F1-F7: constant checks and finite Fourier examples, without taking time limits."""

from fractions import Fraction as F
from math import cos, exp, log, sin, sqrt

import numpy as np
from numpy.fft import fft, fftfreq, ifft


def check_bounds():
    # Bounds used with a >= 1, zeta = epsilon / 4096.
    assert 2 * 15**2 < 25**2
    assert 2 * (5 + (2 + 3 + 6) * 5) <= 200
    assert 2 * (5 + (4 + 6 + 6) * 5) <= 200
    assert 200 * (2 + 1) <= 600
    delta = F(200, 4096)
    assert 5 * delta**2 < 1
    assert 1 - delta**2 > F(99, 100)**2
    assert delta + F(600, 4096) / F(99, 100) < F(1, 2)


def norm2(x):
    return float(np.sum(abs(x)**2))


def norm(x):
    return sqrt(norm2(x))


def example(a, budget=None, n=8192):
    # sigma=1, E=2a, u=2a. The displacement of the origin by half a grid
    # cell makes the left/right test symmetric on the finite grid.
    halfwidth = 112.
    dx = 2 * halfwidth / n
    x = (np.arange(n) - n / 2 + 0.5) * dx
    k = 2 * np.pi * fftfreq(n, dx)
    observed_left = x < 0
    e, u = 2 * a, 2 * a
    clipped = np.clip(k, -e, e)
    ramp = np.clip(abs(k) / a - 1, 0, 1)
    window = 1 - 3 * ramp**2 + 2 * ramp**3
    assert np.max(abs(window[abs(k) >= e])) == 0
    packet = np.exp(-0.5 * k**2 + 1j * k * (x[0] - a)) * window
    packet /= norm(packet)
    assert abs((abs(packet)**2 @ (e + clipped)) - e) < 1e-12
    assert min(e + clipped) == 0 and max(e + clipped) == 2 * e

    def free(t):
        return ifft(packet * np.exp(-1j * t * clipped), norm="ortho")

    def evolve(vector, s):
        # A common phase drops out of every probability and norm below.
        return ifft(fft(vector, norm="ortho") * np.exp(-1j * s * clipped), norm="ortho")

    psi = free(0)
    left = observed_left * psi
    initial = norm2(left)
    past = norm2(observed_left * free(-u))
    assert abs(past + initial - 1) < 1e-12

    def flip(t):
        return norm2(evolve(left, t) - observed_left * free(t))

    tested = np.linspace(0, 30, 121)
    forward = max(flip(t) for t in tested)
    backward = flip(-u)
    assert forward <= 4 * initial + 1e-13
    assert backward >= 1 - 5 * initial - 1e-13
    assert max(norm2(observed_left * free(t)) for t in tested) <= initial + 1e-13

    def reference(t):
        right = free(t) * (~observed_left)
        return right / norm(right)

    # A 5-level feedback tree. In the free representation each local
    # projection is Q tensor A + P tensor XAX. Each node carries an
    # unnormalised spinor so that both outcome probabilities are retained.
    def record(schedule):
        leaves = []
        path_costs = []

        def visit(state, spin, t, cost, level, tag):
            if level == 5:
                leaves.append((norm2(state), norm2(spin)))
                path_costs.append(cost)
                return
            wait = schedule * (0.15 + (tag % 5) * 0.17 + 0.05 * level)
            evolved = evolve(state, wait)
            next_cost = cost + norm(evolve(reference(t), wait) - reference(t + wait))
            theta = 0.3 + (0.51 * tag + 0.73 * level) % 1.4
            for result in (0, 1):
                angle = theta + result * np.pi / 2
                axis = np.array([cos(angle), sin(angle)])
                local = np.where(observed_left, axis[::-1, None], axis[:, None])
                filtered = local * np.sum(local * evolved, axis=0)
                ideal = axis * (axis @ spin)
                visit(filtered, ideal, t + wait, next_cost, level + 1, 2 * tag + result)

        visit(np.array([psi, 0 * psi]), np.array([1., 0.]), 0., 0., 0, 1)
        actual, ideal = np.array(leaves).T
        assert abs(actual.sum() - 1) < 1e-12 and abs(ideal.sum() - 1) < 1e-12
        assert np.sum(abs(actual - ideal)) / 2 <= sqrt(initial) + max(path_costs) + 1e-12
        return actual

    baseline, delayed = record(0), record(1)
    tv = np.sum(abs(baseline - delayed)) / 2
    if budget is not None:
        assert abs(e * u - 16 * log(4096 / budget)) < 1e-11
        assert forward <= budget and backward >= 1 - budget and past - initial >= 1 - budget
        assert tv <= budget
        # A finite segment of the F4 integral, sampled only as a numerical check.
        def residual(t):
            spectrum = packet * np.exp(-1j * t * clipped)
            wave = ifft(spectrum, norm="ortho")
            pl = fft(wave * observed_left, norm="ortho")
            return norm(ifft(clipped * pl, norm="ortho") -
                        observed_left * ifft(clipped * spectrum, norm="ortho"))
        sampled = list(map(residual, tested))
        integral = (tested[1] - tested[0]) * (sum(sampled) - 0.5 * (sampled[0] + sampled[-1]))
        assert integral < 600 * exp(-a**2 / 4)
    print(f"{a:8.4f}  {initial:.5g}  {forward:.5g}  {backward:.9g}  {tv:.5g}")


if __name__ == "__main__":
    check_bounds()
    print("a, initial left mass, max sampled future flip, past flip, feedback TV")
    # First three cases show visible errors outside the conservative F1 prescription.
    for width in (1.5, 2.5, 3.5):
        example(width)
    for eps in (0.5, 0.01, 1e-4):
        example(2 * sqrt(log(4096 / eps)), eps)
    print("F1-F7 finite checks passed")
