"""v40 I. Rare high-confidence phase readings on a single two-mode state.

Run from the project root with
    python -B -W error work/internal-witness/rare_test.py

The large-shell estimates use outward rational intervals and logarithms. The
different numerical experiment after them checks finite-dimensional effects.
No files are read from or written to disk beyond ordinary module imports.
"""
from fractions import Fraction as F
from math import comb, factorial

import numpy as np
from scipy.linalg import expm
from scipy.special import roots_legendre

if __package__:
    from . import phase_test as ph
else:
    import phase_test as ph


def log_reduced(x):
    """Exact rational enclosure of ln(x) on [1, 2]."""
    assert 1 <= x <= 2
    t = (F(x)-1)/(F(x)+1)
    lower = 2*sum(t**(2*j+1)/(2*j+1) for j in range(32))
    return lower, lower + 2*t**65/(65*(1-t*t))


def log_box(x):
    """Exact rational enclosure of ln(x) on (0,+infinity)."""
    x = F(x)
    assert x > 0
    k = x.numerator.bit_length()-x.denominator.bit_length()
    m = x/F(2)**k
    if m < 1:
        k -= 1
        m *= 2
    l2, h2 = log_reduced(2)
    l, h = log_reduced(m)
    return l+min(k*l2,k*h2), h+max(k*l2,k*h2)


def sine_square(w):
    """sin^2(w*pi/360), w=1 or 10 degrees, enclosing pi by Machin."""
    assert w in (1, 10)
    pl, phigh = ph.pi_bounds()
    scale = 10**32
    lo = F((pl*scale)//1, scale)*w/360
    hi = F(-((-phigh*scale)//1), scale)*w/360
    assert 0 < lo <= hi < F(1, 10)
    def partial(x,j):
        return sum((-1)**i*x**(2*i+1)/factorial(2*i+1) for i in range(j+1))
    return partial(lo, 7)**2, partial(hi, 8)**2


def minus_log1m(d):
    """Enclose -ln(1-d); use the series at d=0 to avoid cancellation."""
    assert 0 < d < F(1, 1000)
    v = d + d*d/2 + d**3/3
    return v, v+d**4/(4*(1-d))


def probability_logs(r, Xlo, Xhi, clo, chi, gaplo):
    """Probability of this exact total count, not a sampling rate per unit time.

    X=x/(1+x), Y=y/(1+y), z=Y/X. With G_r=sum_{m=0}^r z^m,
    p=(1-X)(1-Y) X^r G_r=X^(r+1) (1-z^(r+1))/(2c).  No power
    X^r is evaluated directly.  gaplo bounds 1-z from below.
    """
    assert (r+1)*gaplo > 500
    # z^(r+1) <= exp(-500) < 2^(-500) < 10^(-150).
    # ln(1-u) >= -2u for 0 <= u <= 1/2.
    assert 2**500 > 10**150
    lo = (r+1)*log_box(Xlo)[0] - log_box(2*chi)[1] - F(2,10**150)
    hi = (r+1)*log_box(Xhi)[1] - log_box(2*clo)[0]
    assert lo < hi < 0
    l10, h10 = log_box(10)
    return lo/l10, hi/h10


def outward_interval(lo, hi, digits=4):
    """Human-readable decimal bounds with integer arithmetic."""
    assert lo <= hi
    unit = 10**digits
    def fmt(k):
        i, j = divmod(abs(k), unit)
        return ("-" if k<0 else "")+str(i)+"."+str(j).zfill(digits)
    return "["+fmt((lo*unit)//1)+", "+fmt(-((-hi*unit)//1))+"]"


def large_shells():
    # Use the exact same outward intervals as the one-copy test, with no
    # truncation or renormalization of its first-shell energy constraint.
    cboxes, blo, bhi = ph.certify()
    clo, chi = [F(v,ph.S) for v in cboxes[0]]
    blo, bhi = F(blo,ph.S), F(bhi,ph.S)
    assert 0 < clo < chi < blo < bhi
    xlo, xhi = blo+clo, bhi+chi
    Xlo, Xhi = xlo/(1+xlo), xhi/(1+xhi)
    # 1-z = 2c / ((b+c)(1+b-c)), strictly increasing in c and
    # decreasing in b.  Bound this ratio, not 1 minus rounded Y/X.
    gaplo = 2*clo/((bhi+clo)*(1+bhi-clo))
    gaphi = 2*chi/((blo+chi)*(1+blo-chi))
    assert F(49143571,10**14) < gaplo < gaphi < F(49143573,10**14)
    print("1-z in",outward_interval(gaplo,gaphi,18))
    log100lo, log100hi = log_box(100)
    cases = [
        # w, sufficient r from Q^(r+1)<=.01, sufficient r from
        # (r+1)Q^r<=.01, large-scale bracket on log10 p for the first r.
        (10, 1_233_635_755, 7_318_175_782, -907_811_904, -907_811_903),
        ( 1, 123_053_861_491, 857_261_704_682, -90_553_277_600, -90_553_277_540),
    ]
    for w, r, crude, exp_lo, exp_hi in cases:
        sl, sh = sine_square(w)
        # L=-ln Q, Q=1-(1-z) sin^2(w/2). The cap success probability is
        # (1-Q^(r+1))/(1-z^(r+1)) >= 1-Q^(r+1).
        Llo = minus_log1m(gaplo*sl)[0]
        Lhi = minus_log1m(gaphi*sh)[1]
        assert 0 < Llo <= Lhi
        safe = -((-log100hi/Llo)//1)-1
        assert safe == r and (r+1)*Llo >= log100hi
        assert crude*Llo-log_box(crude+1)[1] >= log100hi
        lo, hi = probability_logs(r,Xlo,Xhi,clo,chi,gaplo)
        assert exp_lo < lo < hi < exp_hi
        c_lo, c_hi = probability_logs(crude,Xlo,Xhi,clo,chi,gaplo)
        print("%d deg, cap certificate r=%d, log10 p in %s" %
              (w,r,outward_interval(lo,hi)))
        print("  loose certificate r=%d, log10 p in %s" %
              (crude,outward_interval(c_lo,c_hi)))
        print("  ln(100)/(-ln Q) in",outward_interval(log100lo/Lhi,log100hi/Llo))
    return float(1-(gaplo+gaphi)/2)


def small_shells(z_actual):
    """Verify the spin-coherent POVM and its conditional law independently.

    Basis index j counts species 1; the other occupation is r-j. A phase
    shift exp(-i phi N1) rotates the symmetric superposition to longitude phi.
    """
    eye_err = law_err = cap_err = 0.
    count = 0
    for r in (0,1,2,3,7,12,24,40):
        j = np.arange(r+1)
        root = np.sqrt(np.array([comb(r,int(m)) for m in j],dtype=float))
        u, wu = roots_legendre(max(3, r+2))
        angles = np.arange(2*r+5)*(2*np.pi/(2*r+5))
        uu, lam = np.meshgrid(u, angles, indexing='ij')
        q, angle = uu.ravel(), lam.ravel()
        integration = np.repeat(wu/(2*len(angles)), len(angles))
        a = np.sqrt((1+q)/2)
        b = np.sqrt((1-q)/2)*np.exp(1j*angle)
        states = root * a[:,None]**j * b[:,None]**(r-j)
        norm = np.sum(abs(states)**2,axis=1)
        assert np.max(np.abs(norm-1)) < 1.e-13
        povm = (r+1)*(states.T*integration) @ states.conj()
        eye_err = max(eye_err,float(np.max(abs(povm-np.eye(r+1)))))
        v = np.sqrt(j[1:]*j[-1:0:-1])
        R = expm(np.pi/4*(np.diag(v,1)-np.diag(v,-1)))
        for z in (.2,.83,z_actual):
            weights = z**(r-j)
            G = np.sum(weights)
            ini = (R*(weights/G)) @ R.T
            for phi in (.0,.349,1.5,4.6):
                phase = np.exp(-1j*phi*j)
                rho = phase[:,None]*ini*phase.conj()[None,:]
                born = (r+1)*np.sum((states.conj() @ rho)*states,axis=1)
                s = np.sqrt(1.-q*q)*np.cos(angle-phi)
                predicted = (r+1)*((1+z+(1-z)*s)/2)**r / G
                law_err = max(law_err,float(np.max(abs(born-predicted))))
                assert abs(integration @ born - 1) < 1.e-12
                count += 1
            for theta in (np.pi/180,np.pi/18,.8):
                c = np.cos(theta)
                # Integrate the density in a polar frame about n_phi.
                s = c+(u+1)*(1-c)/2
                num = .25*(1-c)*(r+1)*np.dot(wu,((1+z+(1-z)*s)/2)**r)/G
                lnQ = np.log1p(-(1-z)*np.sin(theta/2)**2)
                exact = np.expm1((r+1)*lnQ)/np.expm1((r+1)*np.log(z))
                cap_err = max(cap_err,abs(num-exact))
    assert eye_err < 1.e-12 and law_err < 1.e-11 and cap_err < 1.e-12
    print("8 complete small-shell POVMs, %d density tests and 72 cap integrals passed."
          % count)
    print("All large-r counts are sufficient for 99 percent conditional coverage, "
          "not minimum counts or unconditional success guarantees.")


if __name__ == '__main__':
    small_shells(large_shells())
