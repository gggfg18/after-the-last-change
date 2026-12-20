"""C1-C8. Run with python -B -W error work/internal-witness/energy_test.py.

The matrices are finite sections of the step-function subspace. A right shift
on a finite array is a TRUNCATED partial isometry, not the isometry on L^2.
Only compact blocks staying inside the padded array test the star-homomorphism
identities. A top-edge example explicitly fails that identity. The full-line
comparison uses a cyclic array only for data and times that never wrap.

Continuum checks use scalar quadratures and a positive-frequency example.
They do not prove the Hardy-space existence theorem for arbitrary envelopes,
nor do finite cutoffs solve an infinite-time or infinite-dimensional problem.
All data are generated here, with fixed seed. No file writes or network.
"""
from math import atan2, atan, cos, exp, erfc, hypot, log, pi, sin, sqrt, tan
import cmath
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre


rng = np.random.default_rng(401203)
errors = {}


def check(name, actual, expected, tol=3e-11):
    err = float(np.max(np.abs(actual-expected))/(1.+np.max(np.abs(expected))))
    assert np.isfinite(err) and err < tol, (name, err, tol)
    errors[name] = max(errors.get(name, 0.), err)


def adj(x):
    return x.conj().T


def column(n, width):
    x = np.zeros(n, dtype=complex)
    x[:width] = rng.normal(size=width)+1j*rng.normal(size=width)
    return x/np.linalg.norm(x)


def rank(x, y=None):
    return np.outer(x, x.conj() if y is None else y.conj())


def step_sections():
    n, width, last, travel = 28, 8, 12, 18
    ident = np.eye(n, dtype=complex)
    full = np.eye(n+1, dtype=complex)
    v = full[:, -1]
    j = np.eye(2*n, dtype=complex)[:, n:]
    shift = [np.eye(n, k=-h, dtype=complex) for h in range(travel+1)]
    q = [ident-s@adj(s) for s in shift]
    f = column(n, last)
    phi = column(n, width)
    f0 = j@f
    k = sum(rank(column(n,width),column(n,width)) for _ in range(3))
    ell = sum(rank(column(n,width),column(n,width)) for _ in range(3))
    lam, mu = .42-.1j, -.32+.6j

    def right(h, x):
        return shift[h]@x@adj(shift[h])

    def ext(h, x):
        # W X W* plus the second summand written as Kraus operators.
        w = full.copy()
        w[:-1, :-1] = shift[h]
        out = w@x@adj(w)
        out[:-1,:-1] += x[-1,-1]*q[h]
        return out

    def tilde(l, x):
        out = l*full
        out[:-1,:-1] += x
        return out

    # The finite defect is real. Compact elements touching the outer
    # boundary do not model the infinite-dimensional right shift.
    edge = rank(ident[:,0],ident[:,-1])
    assert np.linalg.norm(adj(shift[1])@shift[1]-ident) == 1.
    defect = right(1, edge@adj(edge))-right(1,edge)@adj(right(1,edge))
    assert np.linalg.norm(defect) == 1.
    trials = 0
    for t in range(travel+1):
        assert width+t <= n
        a = lam*ident+right(t,k)
        b = mu*ident+right(t,ell)
        check("section-product", a@b,
              lam*mu*ident+right(t,lam*ell+mu*k+k@ell))
        check("section-adjoint", adj(a), lam.conjugate()*ident+right(t,adj(k)))
        check("section-norm", np.linalg.norm(right(t,k),2),np.linalg.norm(k,2))
        check("unital",ext(t,full),full)
        check("restriction",ext(t,tilde(lam,k)),tilde(lam,right(t,k)))
        g = adj(shift[t])@f
        m = float(np.sum(abs(f[t:])**2))
        check("tail",np.vdot(g,g),m)
        assert (m == 0.) == (t >= last)
        # A rank-one compact contraction attains the remaining weight.
        if t < last:
            test = rank(g)/m
            check("ideal-weight",np.vdot(f,right(t,test)@f),m)
        # Dual channel and the whole-line translation give the same
        # expectation for the specified half-line observables.
        rho = rank(np.r_[g,0.])+(1.-m)*rank(v)
        check("trace",np.trace(rho),1.)
        check("dual",np.trace(rho@tilde(lam,k)),np.vdot(f,a@f))
        state_on_line = np.roll(f0,-t)
        assert n-t >= 0 and last <= n
        check("full-line",np.vdot(state_on_line,
             (lam*np.eye(2*n)+j@k@adj(j))@state_on_line),np.vdot(f,a@f))
        if t >= last:
            check("quotient",np.vdot(f,a@b@f),lam*mu)
            check("vacuum",rho,rank(v))
            assert np.linalg.norm(state_on_line[:n]) > .99999

        # The finite extension channel is UCP also at the upper edge;
        # unlike the homomorphism check it needs no support restriction.
        psi = column(n+1,n+1)
        effect = rank(psi)
        kraus = np.zeros_like(full)
        kraus[:-1,:-1] = shift[t]
        kraus[-1,-1] = 1.
        image = kraus@effect@adj(kraus)
        for i in range(t):
            d = rank(full[:,i],v)
            image += d@effect@adj(d)
        check("kraus",ext(t,effect),image)
        check("dual-full",np.trace(rho@effect),
              np.vdot(np.r_[f,0.],image@np.r_[f,0.]))
        for h in range(travel+1-t):
            check("defect-cocycle",q[t+h],q[t]+right(t,q[h]))
            check("semigroup",ext(t+h,effect),ext(t,ext(h,effect)))
            trials += 1

        projection = rank((v+np.r_[phi,0.])/sqrt(2.))
        complement = full-projection
        wrong = projection@ext(t,complement)@projection
        wrong += complement@ext(t,projection)@complement
        flip = np.vdot(v,wrong@v).real
        check("coherent-flip",flip,(1.-np.vdot(phi,shift[t]@phi).real)/2.)
        if t:
            assert flip > 0.
        if t >= width:
            check("orthogonal",flip,.5)
    print("C1-C3: 19 padded shifts, %d channel compositions; "
          "outer-edge homomorphism defect %.1f" % (trials,np.linalg.norm(defect)))


def integral(f, low=0., high=np.inf, tol=3e-12):
    return quad(f,low,high,epsabs=tol,epsrel=tol,limit=400)[0]


def cint(f, low=0., high=np.inf):
    return integral(lambda x: f(x).real,low,high)+1j*integral(
        lambda x: f(x).imag,low,high)


def cauchy_packet():
    # psi(x)=sqrt(a/pi)/(a+i*x). Normalized spectral amplitude
    # sqrt(2*a)*exp(-a*p), p>=0, with phase exp(-i*p*x).
    # For the positive compact probe |phi><phi| use
    # phi(x)=sqrt(2*a/pi)/(a-i*x) on x>=0. Its overlap with psi(x+t)
    # is -sqrt(2)*a/(pi*t)*log(1+i*t/a), with the continuous t=0 value.
    cases = 0
    for a in (.5,1.,2.5):
        wave = lambda x: sqrt(a/pi)/(a+1j*x)
        probe = lambda x: sqrt(2*a/pi)/(a-1j*x)
        check("normalization",integral(lambda x: abs(wave(x))**2,-np.inf),1.)
        check("first-moment",integral(lambda p: 2*a*p*exp(-2*a*p)),1/(2*a))

        def amp(t):
            return (-1j*sqrt(2)/pi if t == 0. else
                    -sqrt(2)*a*cmath.log(1.+1j*t/a)/(pi*t))

        for t in (0.,.05,.25,1.,3.,8.,12.):
            spectral = cint(lambda p: sqrt(a/pi)*cmath.exp(-(a+1j*t)*p))
            check("positive-frequency",spectral,wave(t))
            overlap = cint(lambda x: probe(x).conjugate()*wave(x+t))
            check("compact-probe",overlap,amp(t))
            assert 0. < abs(overlap)**2 < atan2(a,t)/pi
        # Map the entire tail to [0,1], even for t much greater than 1.
        for t in np.r_[0.,np.geomspace(1.e-5,1.e6,39)]:
            scale = hypot(a,t)
            numeric = integral(lambda u: a*scale/pi/(
                (a*(1.-u))**2 + (t*(1.-u)+scale*u)**2),0.,1.)
            exact = atan2(a,t)/pi
            check("tail-ratio",numeric/exact,1.)
            cases += 1
        # Substitution t=tan(theta) removes the Cauchy weight in C5.
        # This example is even in real t. The Poisson bound at -i uses
        # both halves of the real axis and p(t)=|amp(t)|^2.
        lhs = integral(lambda th: -2.*log(abs(amp(tan(th)))),0.,pi/2.)
        rhs = -pi*log(abs(amp(-1j)))
        assert 0. < lhs <= rhs+1.e-10
        print("C5: a=%.2g, half-line log integral %.9g, Poisson upper %.9g"
              % (a,lhs,rhs))
    print("C4-C6: %d normalized continuum tails, all strictly positive" % cases)


def stretched():
    # Laplace pair on Re(s)>0: exp(-sqrt(s))/s corresponds to
    # erfc(1/(2*sqrt(p))). Substituting s=1+i*x gives a concrete
    # positive-frequency example for beta=1/2. The unnormalized
    # position density is exp(-sqrt(2*(sqrt(1+x^2)+1)))/(1+x^2).
    def spatial(x):
        s = 1.+1j*x
        return cmath.exp(-cmath.sqrt(s))/s

    def spectral(p):
        return sqrt(2*pi)*exp(-p)*erfc(.5/sqrt(p)) if p > 0. else 0.

    def weight(theta):
        return exp(-sqrt(2.*(1./cos(theta)+1.)))

    norm2 = 2*integral(weight,0.,pi/2.)
    check("parseval",integral(lambda p: spectral(p)**2),norm2)
    for x in (-8.,-1.,0.,.45,2.,5.,10.):
        transformed = cint(lambda p: spectral(p)*cmath.exp(-1j*p*x))/sqrt(2*pi)
        check("laplace",transformed,spatial(x))
        check("modulus",abs(transformed)**2*(1.+x*x),weight(atan(x)))
    for k in (1,2,4,8):
        moment = integral(lambda p: spectral(p)**2*p**k)/norm2
        assert np.isfinite(moment) and moment > 0.
    prev = 1.
    for t in (0.,1.,4.,16.,64.,256.,1024.):
        # x=tan(theta); scale before integration for exponentially small tails.
        c = sqrt(2*t)
        width = atan2(1.,t)
        ratio = integral(lambda u: exp(c-sqrt(2.*(1./sin(width*u)+1.))),0.,1.)
        assert 0. < ratio <= 1.
        upper = exp(-c)*width/norm2
        m = upper*ratio
        assert 0. < m <= upper and m < prev
        prev = m
        if t == 0.:
            check("symmetric",m,.5)
    print("C7: stretched exponential, norm^2 %.9g, m(1024) %.6g, bound %.6g"
          % (norm2,m,upper))


def compression():
    # Positive-momentum compression of |phi><phi|, where
    # phi(x)=sqrt(2*b)*exp(-(b+i*c)*x) on x>=0. Spectral vector
    # g(p)=sqrt(b/pi)/(b-i*(p-c)). Its full positive-frequency squared
    # norm is 1/2+atan(c/b)/pi, strictly between 0 and 1.
    # The finite frequency quadrature tests sampled products only.
    upper = 48.
    nodes,weights = roots_legendre(600)
    p = (nodes+1.)*(upper/2.)
    scale = np.sqrt(weights*(upper/2.))
    a = 1.2
    psi = scale*sqrt(2*a)*np.exp(-a*p)
    check("cut-normalization",np.vdot(psi,psi),1.)
    cases = 0
    for b,c in ((1.,0.),(.7,1.35),(1.6,-.9)):
        amp = lambda k: sqrt(b/pi)/(b-1j*(k-c))
        n2 = integral(lambda k: abs(amp(k))**2)
        check("compression-eigenvalue",n2,.5+atan(c/b)/pi)
        assert 0. < n2 < 1. and n2*(1.-n2)>0.
        g = scale*amp(p)
        cut = (atan((upper-c)/b)+atan(c/b))/pi
        check("cut-probe",np.vdot(g,g),cut)
        for t in (0.,.25,1.,4.,8.):
            v = g*np.exp(1j*t*p)
            overlap = cint(lambda x: sqrt(2*b)*cmath.exp((-b+1j*c)*x)*
                           sqrt(a/pi)/(a+1j*(x+t)))
            check("covariance",np.vdot(v,psi),overlap)
            assert abs(overlap)**2 <= atan2(a,t)/pi
    for t in (0.,.3,1.,3.,7.):
        m = atan2(a,t)/pi
        for length in (1,2,5,12):
            for _ in range(6):
                y = psi.astype(complex)
                # Unit modulus quotient scalar 1. Apply rightmost first.
                for _ in range(length):
                    b = rng.uniform(.8,1.6)
                    c = rng.uniform(-1.,1.)
                    v = scale*sqrt(b/pi)/(b-1j*(p-c))*np.exp(1j*(t+rng.uniform(0.,2.))*p)
                    assert 0. < np.vdot(v,v).real < 1.
                    phase = cmath.exp(1j*rng.uniform(-pi,pi))
                    y += (phase-1.)*v*np.vdot(v,y)
                assert np.linalg.norm(y-psi) <= 2.*length*sqrt(m)+1.e-10
                cases += 1
    print("C8: 3 strictly compressed spectral probes, 15 covariance checks, "
          "%d sampled products" % cases)

    # A finite-rank proxy for the many-factor argument added to C8.
    # It has a kernel in the full space. Test decay only ON ITS RANGE,
    # never infer injectivity in the full Hardy space from a cutoff.
    vectors = []
    for j,b in enumerate((.65,1.3,2.)):
        c = 2.5*j
        vectors.append(2.**(-(j+1)/2.)*scale*sqrt(b/pi)/(b-1j*(p-c)))
    packed = np.column_stack(vectors)
    frame, triangular = np.linalg.qr(packed)
    reduced = triangular@adj(triangular)
    eig = np.linalg.eigvalsh(reduced)
    assert 0. < eig[0] < eig[-1] < 1.
    z = column(len(vectors),len(vectors))
    mean = np.vdot(z,reduced@z).real
    live = frame@z
    check("finite-range",np.vdot(live,packed@(adj(packed)@live)),mean)
    n = 1
    while n <= 2**20:
        y = np.linalg.matrix_power(np.eye(len(z))-reduced,n)@z
        expect = np.vdot(z,y).real
        assert expect >= 1.-n*mean-1.e-12
        if expect <= .5:
            assert n*mean >= .5-1.e-12
        if np.linalg.norm(y) < 1.e-10:
            break
        n *= 2
    assert n <= 2**20 and np.linalg.norm(y) < 1.e-10
    print("C8: finite-rank proxy on range only, norm < 1e-10 at n=%d" % n)


if __name__ == '__main__':
    step_sections()
    cauchy_packet()
    stretched()
    compression()
    print("max |delta|/(1+max|reference|):", " ".join(
        "%s=%.3g" % (k,v) for k,v in sorted(errors.items())))
