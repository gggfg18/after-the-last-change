"""Finite deterministic checks of single-step and whole-path filters in O."""
import numpy as np


def norm2(x):
    return float(np.vdot(x, x).real)


def basis(rng, n):
    z = rng.normal(size=(n, n)) + 1j * rng.normal(size=(n, n))
    return np.linalg.qr(z)[0]


def check_path(initial, steps, t, peak):
    # xi and psi are taken immediately before each gate. Both paths
    # use the same unitary, including all controls for this input.
    xi, psi = initial.copy(), initial.copy()
    lost = price = energy = 0.0
    for q, a, w, u, f, f_norm in steps:
        assert 0 < w <= 1
        x, y = q.conj().T @ xi, q.conj().T @ psi
        lam = t * w * a**2
        d = np.exp(-0.5 * lam)
        chi = q @ (d * y)
        # Compute small losses without subtracting two almost equal norms.
        loss = float((-np.expm1(-lam)) @ np.abs(y)**2)
        assert abs(norm2(psi) - norm2(chi) - loss) <= 3e-14
        kinetic = t * w * norm2(a * d * y)
        assert kinetic <= loss + 3e-14
        f_chi = f @ chi
        left = float(np.vdot(psi, f @ psi).real - np.vdot(chi, f_chi).real)
        right = f_norm * loss + 2*np.sqrt(loss*t*w*norm2(a*(q.conj().T @ f_chi)))
        assert left <= right + 4e-14*f_norm
        if loss > 1e-12:
            peak[0] = max(peak[0], kinetic/loss)
        if right > 1e-10*f_norm:
            peak[1] = max(peak[1], left/right)
        lost += loss
        price += 4*float((-np.expm1(-0.5*lam)) @ np.abs(x)**2)
        energy += 2*t*w*norm2(a*x)
        xi, psi = u @ xi, u @ chi
    final_loss = norm2(initial) - norm2(psi)
    separation = norm2(xi-psi)
    assert abs(final_loss - lost) < 1e-12
    assert max(final_loss, separation) <= price + 1e-12
    assert price <= energy + 1e-12
    if price > 1e-10:
        peak[2] = max(peak[2], final_loss/price)
        peak[3] = max(peak[3], separation/price)
        peak[4] = max(peak[4], price/energy)


def main():
    rng = np.random.default_rng(586217)
    peak = np.zeros(5)
    count = 0
    for n in (2, 5, 11):
        for scale in (0., 1e-4, 0.3, 5., 1e6):
            steps = []
            for j in range(23):
                q, u, v = (basis(rng, n) for _ in range(3))
                a = scale * rng.uniform(-1, 1, n)
                a[0] = 0
                a[-1] = scale * (-1)**j
                w = 1. if j % 3 == 0 else float(10**rng.uniform(-9, 0))
                spec = 10**rng.uniform(-8, 3, n)
                if j % 2:
                    spec[:-1] = 0  # rank-one, generally noncommuting
                f = (v * spec) @ v.conj().T
                steps.append((q, a, w, u, f, spec.max()))
            for t in (0., 1e-6, 0.25, 30.):
                for mass in (0., 0.03125, 1.):
                    initial = np.sqrt(mass) * basis(rng, n)[:, 0]
                    check_path(initial, steps, t, peak)
                    count += 1

    # Alternating nearly aligned projectors approach the factor four.
    steps = []
    for j in range(256):
        angle = (-1)**j * 1e-4
        c, s = np.cos(angle), np.sin(angle)
        q = np.array([[c, -s], [s, c]])
        steps.append((q, np.array([0., 100.]), 1., np.eye(2), np.eye(2), 1.))
    check_path(np.array([1., 0.]), steps, 1., peak)
    assert peak[2] > 0.995
    print("O filter paths", count+1, "steps", count*23 + len(steps))
    print("O maxima kinetic, positive form, loss, distance, price",
          *(f"{x:.9g}" for x in peak))


if __name__ == "__main__":
    main()
