"""Deterministic checks for Appendix A. Python standard library, no file I/O.

Finite matrices check inequalities only. The half-line result uses the
continuum convolution kernels, not a finite replacement of the dynamics.
"""

from cmath import exp
from math import cos, cosh, fsum, pi, sin, sinh, sqrt


def check_readout():
    """A1 and A3 on a Gibbs qubit with an unused scalar central summand."""
    cases = 0
    for gap in (0.02, 0.5, 2, 9):
        p = 1 / (1 + exp(-gap).real)
        off = sqrt(p * (1 - p))
        # Two subnormalized pure branches with equal diagonal and opposite
        # off-diagonals. The x-basis label measurement has success 1/2 + off.
        epsilon = 0.5 - off
        for time in (0, 0.2, 1, 5, 17):
            delta = exp(1j * gap * time) - 1
            # Each Hermitian branch difference has two eigenvalues +/- v.
            v = abs(delta) * off / 2
            with_null_block = 0.5 * sum(abs(x) for x in (v, -v, 0, v, -v, 0))
            projected = 2 * off * abs(sin(gap * time / 2))
            assert abs(with_null_block - projected) < 1e-14
            assert projected <= 4 * max(1, time) * sqrt(epsilon) / (1 - exp(-2).real)
            cases += 1
    return cases


def check_cutoff():
    """A5 for weighted shifts, with exact max-column operator norms."""
    cases = 0
    for step in (1, 7, 23):
        columns = [(i, i + step, (1 + (i % 5)) / 5) for i in range(80)]
        norm = max(w for i, j, w in columns)
        derivative = max(abs(j - i) * w for i, j, w in columns)
        for r in (0, 5, 16, 37, 79):
            for s in (1, 3, 16, 30, 57, 100):
                tail = max((w for i, j, w in columns if i <= r and j > s), default=0)
                assert tail <= (r * norm + derivative) / s + 1e-14
                cases += 1
    return cases


def packet(n, steps):
    """A9 via the autocorrelation of sqrt(2/n) sin(pi u/n) on [0,n]."""
    # The integrands decay exponentially outside this quadrature interval.
    length = min(128, n)
    h = length / steps

    def moments(j):
        r = h * j
        angle = pi * r / n
        ac = (1 - r / n) * cos(angle) + sin(angle) / pi
        weight = 1 if j in (0, steps) else (4 if j % 2 else 2)
        kernel_d = 1 / (4 * pi * cosh(r / 2))
        kernel_d2 = (r / sinh(r / 2) if j else 2) / (8 * pi**2)
        return weight * ac * kernel_d, weight * ac * kernel_d2

    values = [moments(j) for j in range(steps + 1)]
    d, d2 = (2 * h / 3 * fsum(col) for col in zip(*values))
    r2 = 0.25 - d2
    epsilon = 0.5 - 2 * d**2
    assert 0 < epsilon <= 4 * r2
    return n**2 * epsilon, n**2 * r2, 0.5 - epsilon - 2 * r2


def main():
    print("A1/A3 Gibbs and null block tests:", check_readout())
    print("A5 spectral cutoff tests:", check_cutoff())
    print("A9 n, n^2 epsilon, n^2 r^2, lower bound T(t) for disjoint packets")
    for n in (32, 128, 512, 2048):
        fine = packet(n, 32768)
        coarse = packet(n, 16384)
        assert max(abs(a - b) for a, b in zip(fine, coarse)) < 1e-7
        print(n, *(f"{x:.8f}" for x in fine))
    assert abs(fine[0] / (pi**4 / 2) - 1) < 0.01
    assert abs(fine[1] / (pi**4 / 4) - 1) < 0.01
    assert fine[2] > 0.4999
    print("PASS")


if __name__ == "__main__":
    main()
