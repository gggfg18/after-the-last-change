"""Numerical checks of the conformal scalar Dirichlet wall, Appendix H.

Run python -B -W error wall.py. Standard library only. These computations
check finite cases and explicit analytic bounds, not the asymptotic proof.
"""
from bisect import bisect_right
from math import (comb, cos, exp, floor, lgamma, log, log1p, pi, sin, sinh, sqrt,
                  tanh)


def wall_value(u, ell, omega):
    """Regular radial solution at the outer wall, divided by ell!.

    Starting with sin(omega*x), apply coth(x) - d/dx / j at step j.
    The derivative update uses the previous radial ODE. No shooting from
    the singular endpoint and no approximate boundary condition there.
    """
    v, dv = sin(omega*u), omega*cos(omega*u)
    c, a = 1/tanh(u), 1/sinh(u)**2
    for j in range(1, ell+1):
        v, dv = c*v - dv/j, c*dv + (omega**2/j - j*a)*v
    return v


def modes(u, energy):
    """List (frequency, angular momentum) without magnetic degeneracy.

    At consecutive Dirichlet roots of the previous equation the new
    solution alternates sign. Between poles, the old logarithmic derivative
    at U is strictly decreasing in omega^2 (Sturm's identity). Monotonicity
    of the potential excludes an extra first root below the old ground.
    """
    roots = [n*pi/u for n in range(1, floor(energy*u/pi)+1)]
    ell = 0
    while roots:
        for w in roots:
            yield w, ell
        ell += 1
        new = []
        for lo, hi in zip(roots, roots[1:]+[energy]):
            first = wall_value(u, ell, lo)
            if first*wall_value(u, ell, hi) > 0:
                continue
            for _ in range(48):
                mid = (lo+hi)/2
                if first*wall_value(u, ell, mid) > 0:
                    lo = mid
                else:
                    hi = mid
            new.append((lo+hi)/2)
        roots = new


def stencil_count(u, ell, omega, mesh):
    """Independent tridiagonal Sturm count below omega^2, step U/mesh."""
    h = u/mesh
    pivot, count = 1., 0
    for j in range(1, mesh):
        x = j*h
        diag = 2 + h*h*(ell*(ell+1)/sinh(x)**2 - omega**2)
        pivot = diag if j == 1 else diag - 1/pivot
        if abs(pivot) < 1e-24:
            pivot = -1e-24
        count += int(pivot < 0)
    return count


def radial_check():
    u, energy = 5.1, 2.08
    all_modes = list(modes(u, energy))
    for ell in (0, 1, 2, 5, 12):
        freqs = [w for w, l in all_modes if l == ell]
        assert freqs
        for i, w in enumerate(freqs):
            assert stencil_count(u, ell, w-2e-6, 4096) == i
            assert stencil_count(u, ell, w+2e-6, 4096) == i+1
            if ell == 1:
                assert abs(sin(w*u)-w*tanh(u)*cos(w*u)) < 1e-12
        assert stencil_count(u, ell, energy, 4096) == len(freqs)
        print("U=5.1 ell=%2d frequencies" % ell, " ".join("%.9f" % w for w in freqs))
    for ell in range(1, 55):
        assert stencil_count(u, ell, energy, 1024) == sum(l == ell for _, l in all_modes)
    assert stencil_count(u, 55, energy, 1024) == 0


def fock(mult, budget, step):
    """Count independently in degeneracy blocks and in labelled modes.

    All costs use integers. step=0 rounds down and step=1 rounds up.
    Agreement of the two prices checks sensitivity to the energy cutoff.
    """
    entries = [(w+step, 2*ell+1) for w, ell in mult]
    labels = [w for w, deg in entries for _ in range(deg)]

    def grouped(pos, left):
        total = 1
        for j in range(pos, len(entries)):
            w, deg = entries[j]
            if w > left:
                break
            for n in range(1, left//w+1):
                total += comb(n+deg-1, n)*grouped(j+1, left-n*w)
        return total

    def labelled(pos, left):
        last = bisect_right(labels, left, lo=pos)
        total = 1+last-pos
        for j in range(pos, last):
            if 2*labels[j] > left:
                break
            total += labelled(j, left-labels[j])-1
        return total

    result = grouped(0, budget)
    assert result == labelled(0, budget)
    return result


def finite_example(u, energy):
    specs = sorted(modes(u, energy))
    c_e = .5*log1p(energy**2)
    beta = u*u/(2*pi)
    rank = 0
    z = 0.
    for w, ell in specs:
        assert pi/u <= w+1e-12 <= energy+1e-10
        assert log(ell+1) <= u-pi/w+c_e+1
        rank += 2*ell+1
        assert log(rank) <= log(u*energy/pi)+2*(u-pi/w+c_e+1)
        assert 2*(u-pi/w) <= beta*w+1e-12
        z += (2*ell+1)*exp(-beta*w)
    assert z <= (u*energy/pi)*exp(2*(c_e+1))*(1+log(rank))
    scale = 10**9
    prices = [(floor(scale*w), ell) for w, ell in specs]
    d = fock(prices, round(scale*energy), 0)
    assert d == fock(prices, round(scale*energy), 1)
    assert d >= 1+rank
    # All words of n modes overcount bosonic occupations. Include vacuum.
    nmax = floor(energy*u/pi)
    assert log(d) <= beta*energy+log(sum(z**n for n in range(nmax+1)))
    # A sharper canonical bound, retaining Bose rather than word weights.
    beta2 = beta-u*log(u)/(4*pi)
    log_z = -sum((2*l+1)*log1p(-exp(-beta2*w)) for w, l in specs)
    assert log(d) <= beta2*energy+log_z
    print("U=%.2f E=%.2f lmax=%d N=%d D=%d log(D)=%.7f" %
          (u, energy, max(l for _, l in specs), rank, d, log(d)))


def analytic_bounds(u, energy):
    """Evaluate the actual trial lower bound and a conservative word bound."""
    beta0 = u*u/(2*pi)
    cutoff = floor(exp(u/2)/(u*u))
    n_modes = (cutoff+1)**2
    # Stable form of cutoff*(cutoff+1)/sinh(U/2)^2.
    v = 4*(cutoff*exp(-u/2))*((cutoff+1)*exp(-u/2))/(1-exp(-u))**2
    trial = sqrt((2*pi/u)**2+v)
    n = floor(energy/trial)
    low = log(comb(n_modes+n-1, n))
    c = energy/pi * exp(log1p(energy**2)+2)
    logn = log(c*u)+2*u
    # z(beta0) <= c*U*(1+log N(E)); the extra exponent contributes U^-3.
    z = c*(1+logn)/u**2
    beta = beta0+3*u*log(u)/pi
    # Sum over words truncated at nmax even when z exceeds one.
    nmax = floor(energy*u/pi)
    high = beta*energy+log(nmax+1)+nmax*max(0, log(z))
    return low/(energy*beta0), high/(energy*beta0)


def shells(u):
    """Second-term checks at E=1. Shift log-shells left by two units.

    Shell j has exp(a-2) <= ell < exp(a-1), a=U/2+j. The potential
    at a+s is at most 5 exp(-2s). Its sine trial expectation is at most
    5 pi^2/(2d^3), d=U-a. The common linear majorant cancels for sum j=0.
    """
    width = floor(sqrt(u))
    base = 2*pi/u+28*pi/u**2
    particles = floor(1/base)
    for j in range(-width, width+1):
        a = u/2+j
        d = u-a
        l_lo = floor(exp(a-2))+1
        l_hi = floor(exp(a-1))
        assert log((l_hi+1)**2-l_lo**2) >= 2*a-4
        trial = pi/d*sqrt(1+5/(2*d))
        assert trial <= base+4*pi*j/u**2
    # Integer convolution, including the contribution at zero sum.
    counts = [1]
    span = 2*width+1
    for _ in range(particles):
        acc = 0
        updated = []
        for j in range(len(counts)+span-1):
            if j < len(counts):
                acc += counts[j]
            if j >= span:
                acc -= counts[j-span]
            updated.append(acc)
        counts = updated
    zero = counts[particles*width]
    assert zero == max(counts) and zero*len(counts) >= span**particles
    low = particles*(u-4)+log(zero)-lgamma(particles+1)
    beta2 = u*u/(2*pi)-u*log(u)/(4*pi)
    # Saddle exponent in the canonical upper bound.
    for j in range(1001):
        x = 1+7*j/1000
        exponent = 2*u-2*u/x-beta2*pi*x/u
        bound = 1-u*(x-2)**2/16 if x <= 4 else -u*x/16
        assert exponent <= .5*log(u)+bound
    print("U=%4d zero-sum shell lower bound minus two terms, /U: %.6f" %
          (u, (low-beta2)/u))


if __name__ == "__main__":
    radial_check()
    for args in ((4.2, 2.2), (5.1, 2.08), (6.75, 1.98)):
        finite_example(*args)
    print("Explicit lower and upper bounds divided by E U^2/(2 pi), E=1")
    for u in (32, 64, 128, 256, 512, 1024):
        a, b = analytic_bounds(u, 1.)
        assert 0 < a < 1 < b
        print("U=%4d %.6f %.6f" % (u, a, b))
    for u in (64, 128, 256, 512, 1024):
        shells(u)
