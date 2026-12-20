"""Finite checks for C1--C6, independent of package paths. NumPy and SciPy only."""
from math import pi, exp, sqrt, log
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre


def grid(n):
    x, w = roots_legendre(n)
    return (x+1)*.5, w*.5


def shape(x, flat=False):
    """Unnormalised bump and derivative on (0,1)."""
    y = 1/(1-x)
    if flat:
        # Beyond y=10 the function and derivative round to zero.
        e = np.exp(np.minimum(y, 10.0))
        val = np.exp(-1/x-e)
        return val, val*(1/x**2-e*y*y)
    val = np.exp(-1/x-y)
    return val, val*(1/x**2-y**2)


xx, ww = grid(240)
norm = sqrt(ww @ shape(xx)[0]**2)
gradient = ww @ (shape(xx)[1]/norm)**2
b = .45


def inv_radius(t):
    return 1+b/np.sqrt(1+t)


def hubble(t):
    return inv_radius(t) + .5*b/(1+t)**1.5/inv_radius(t)


def dy(t, v):
    """Exact integral of K from t to t+v."""
    return v*(1+2*b/(np.sqrt(1+t)+np.sqrt(1+t+v)))


def kernel(t, w, frozen=False):
    """Compute 4*pi^2 V via C2 by Duffy quadrature for the diagonal log."""
    x, wt = grid(150)
    h = x[:, None]
    r = (1-h)*x[None, :]**4
    df1 = shape(h)[1]
    df2 = shape(h+r)[1]
    j = w*r if frozen else dy(t+w*h, w*r)
    ell = -np.log(-np.expm1(-j))
    kernel2 = ell*df1*df2*(1-h)*4*x[None, :]**3
    second = 2*(wt @ kernel2 @ wt)/(w*norm**2)
    k = np.ones_like(x) if frozen else inv_radius(t+w*x)
    first = wt @ (k*(shape(x)[0]/norm)**2)
    assert -1e-11 <= second <= pi*pi/3*gradient/(w*w)+1e-11
    return first, second


def direct_modes(start, w):
    """Compute positive-frequency integral via a compact conformal coordinate.

    x=1-exp(-int K), so inverting it reduces to a quadratic in sqrt(1+t).
    Quadrature parameters below target the bounded w used by check_modes.
    """
    q, wt = grid(520)
    end = -np.expm1(-dy(start, w))
    x = end*q
    y = -np.log1p(-x)
    z = sqrt(1+start)
    d = y/(np.sqrt((z+b)**2+y)+z+b)
    u = d*(d+2*z)
    g = shape(u/w)[0]/(sqrt(w)*norm)
    v, qw = grid(560)
    k = 840*v
    transform = np.exp(-1j*np.outer(k, x)) @ (wt*end*g)
    return 840*(qw @ (k*abs(transform)**2))


def check_modes():
    for t in [0., 3., 19.]:
        radius = quad(lambda v: exp(-dy(t, v))*inv_radius(t+v)/inv_radius(t),
                      0, np.inf, epsabs=1e-12)[0]
        assert abs(radius*inv_radius(t)-1) < 1e-10
        c = (1-exp(-hubble(0)))/hubble(0)
        assert c*(hubble(t+1)-1) <= inv_radius(t)-1 <= hubble(t)-1
        w = 1.25
        analytic = sum(kernel(t, w))
        positive = direct_modes(t, w)
        assert abs(analytic-positive) < 3e-8, (t, analytic, positive)
        print("C1 t=%g   4pi^2 V   horizon %.8f    modes %.8f" %
              (t, analytic, positive))
    ratios = []
    for w in [12., 36., 108., 324.]:
        t = 2*w
        a, y = kernel(t, w)
        _, ref = kernel(t, w, frozen=True)
        assert abs(y-ref) <= pi*pi/3*(hubble(t)-1)*gradient/w**2
        ratios.append((a+y-1-ref)/(hubble(t)-1))
        step = t*1e-4
        slope = (sum(kernel(t-step, w))-sum(kernel(t+step, w)))/(2*step)
        assert .03 < slope*(1+t)**1.5 < .3
    assert min(ratios) > .25 and max(ratios) < 1.05
    print("C1 normalised response, w=(12,36,108,324)",
          " ".join("%.6f" % x for x in ratios))


def check_covariances():
    widths = [1.7, 2.4, 3.2, 4., 4.1, 4.8, 5.6, 6.5]
    pos = np.r_[0., np.cumsum(np.array(widths)+1)[:-1]]
    weights = ww*shape(xx)[0]/norm
    def matrix(start, frozen):
        m = np.zeros((len(widths), len(widths)))
        for i, wi in enumerate(widths):
            m[i, i] = sum(kernel(start+pos[i], wi, frozen))
            for j in range(i+1, len(widths)):
                wj = widths[j]
                u = start+pos[i]+wi*xx[:, None]
                v = start+pos[j]+wj*xx[None, :]
                q = v-u if frozen else dy(u, v-u)
                k = 1 if frozen else inv_radius(u)*inv_radius(v)
                cross = k*np.exp(-q)/np.expm1(-q)**2
                m[i, j] = m[j, i] = -sqrt(wi*wj)*(weights @ cross @ weights)
        return m/(4*pi*pi)
    ref = matrix(0, True)
    low = 1/(4*pi*pi)
    high = (hubble(0)+pi*pi/3*gradient/min(widths)**2)/(4*pi*pi)
    for start in [0., 32., 128.]:
        m = matrix(start, False)
        eig = np.linalg.eigvalsh(m)
        assert low <= eig[0] <= eig[-1] <= high
        mu = np.exp(-2*np.diag(m))
        cov = np.outer(mu, mu)*(np.cosh(4*m)-1)
        cov[np.diag_indices_from(m)] = 1-mu**2
        assert 0 < np.linalg.eigvalsh(cov)[0] < np.linalg.eigvalsh(cov)[-1] <= high/low
        # Direct Gaussian divergence and the Frobenius bound in C3.
        a = np.linalg.solve(ref, m)
        d = .5*(np.trace(a)-len(a)-np.linalg.slogdet(a)[1])
        hs = np.sum((m-ref)**2)
        assert 0 < d <= .25*(high/low)**2*hs/(low**2)
        print("C2/C3 correlated windows t=%g    D %.8f   HS^2 %.9g" %
              (start, d, hs))


def check_cubic():
    # Model band lengths give U_j=j+2, testing the borderline allocation.
    for scale in (3., 12., 48.):
        a = 2.**(-np.arange(100))
        lengths = a**-3
        total = 1+np.cumsum(lengths*a**3)
        width = scale*np.sqrt(total)/a
        n = np.floor(lengths/(2*width))
        price = np.sum(n/width**2)*gradient/(4*pi)
        assert 0 < price < gradient/(4*pi*scale**3)
        signal = np.sum(n*a**2)/4
        assert signal >= (sqrt(total[-1])-1)/(8*scale)-np.sum(a**2)/4
        print("C4 scale %g   price %.9g   signal proxy %.7g" %
              (scale, price, signal))


def check_endpoint():
    core = np.zeros_like(xx)
    deriv = np.zeros_like(xx)
    mask = (xx > .25) & (xx < .75)
    core[mask], deriv[mask] = shape(2*xx[mask]-.5)
    core *= sqrt(2)/norm
    deriv *= 2*sqrt(2)/norm
    tail, dtail = shape(xx)
    flat, dflat = shape(xx, True)
    dflat /= sqrt(ww @ flat**2)
    for w in (8., 32., 128., 256.):
        val = core+exp(-w)*tail/norm
        d = (deriv+exp(-w)*dtail/norm)/sqrt(ww @ val**2)
        redshift = np.exp(-w*(1-xx))
        c5 = ww @ (redshift*d*d)
        assert 0 < c5 <= 2*gradient*(4*exp(-w/4)+exp(-2*w))
        c6 = ww @ (redshift*dflat**2)
        assert 0 < c6 <= ww @ (dflat**2)*exp(-w/log(w))+1e7*exp(-w)
        print("C5/C6 w=%g    4pi w^2 E_end %.7g  %.7g" % (w, c5, c6))


if __name__ == "__main__":
    check_modes()
    check_covariances()
    check_cubic()
    check_endpoint()
