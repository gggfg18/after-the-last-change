"""Finite checks for D/F/G/I. No external data or optional packages.

D uses smooth functions with support in one proper ball of S^3.  The
four-shell projection is only a finite-dimensional consistency check.
No truncation is asserted to preserve the continuum local algebra.
"""
from math import cos, exp, log1p, pi, sin, sqrt
import numpy as np
from scipy.integrate import quad


SEED = 405017
MAX = {}


def check(label, lhs, rhs, tol=3.e-11):
    err = float(np.max(np.abs(np.asarray(lhs)-np.asarray(rhs))))
    assert np.isfinite(err) and err < tol, (label, err)
    MAX[label] = max(MAX.get(label, 0.), err)


def leq(label, lhs, rhs):
    check(label, np.maximum(np.asarray(lhs)-np.asarray(rhs), 0.), 0.)


def adj(X):
    return X.T.conj()


def comm(X, Y):
    return X@Y-Y@X


def tr(X):
    v = np.trace(X)
    check("real trace", v.imag, 0.)
    return float(v.real)


def trace_norm(X):
    return float(np.sum(np.linalg.svd(X, compute_uv=False)))


def dist(X, Y):
    return .5*trace_norm(X-Y)


def c(n):
    # HL41. Integrate at the full amplitude, independently of any
    # finite frequency series used for the checks below.
    def f(t):
        if cos(t) >= 0.:
            return 0.
        return sin(t)*exp(1./cos(t))*sin(n*t)
    return 4*pi*2.**(-24)*quad(f, pi/2., pi, epsabs=2.e-13)[0]


def d_local_modes(rng):
    # Select 20 centres inside a ball of radius 1.27 in S^3; each test
    # function is a smooth radial bump with support radius 0.08.
    m, R, h = 20, 1.27, .08
    sites = []
    while len(sites) < m:
        x = rng.normal(size=4)
        x /= np.linalg.norm(x)
        if x[0] > cos(R-h):
            sites.append(x)
    sites = np.array(sites)
    assert np.all(np.arccos(sites[:, 0])+h < R) and R < pi

    def cap(n):
        # Spherical mean of a degree n-1 harmonic at distance hu
        # equals its central value times sin(nhu)/(n*sin(hu)).
        def term(u):
            if u >= 1.:
                return 0.
            t = h*u
            return exp(-1./(1.-u*u))*sin(n*t)*sin(t)/n
        return quad(term, 0., 1., epsabs=1.e-15)[0]

    # Addition theorem K_n(x,y)=n U_{n-1}(x.y)/(2 pi^2).
    z = sites@sites.T
    prev, poly = np.zeros_like(z), np.ones_like(z)
    parts = []
    radius = cap(1)
    for n in range(1, 5):
        gram = n*poly/(2*pi*pi)
        eig, vec = np.linalg.eigh(gram)
        k = n*n
        assert eig[-k] > 1.e-7 and max(abs(eig[:-k])) < 1.e-11
        Y = vec[:, -k:]*np.sqrt(eig[-k:])
        check("D addition", Y@Y.T, gram)
        parts.append(Y*(cap(n)/radius)/sqrt(2*n))
        prev, poly = poly, 2*z*poly-prev
    V = np.hstack(parts)
    assert V.shape == (m, 30)
    r = 1./4096
    # First shell can have any allowed positive mean separated from
    # the other shells. Its value here is illustrative. For 2 and 3
    # use G3 exactly, so the + orbit has a 13-fold frequency.
    plus = (0.21+c(1), r, r, abs(c(4))+2.**(-14)+c(4))
    minus = (0.21-c(1), r-2*c(2), r-2*c(3), abs(c(4))+2.**(-14)-c(4))
    kappa = np.concatenate([np.full(n*n, log1p(1./u))
                            for group in (plus, minus)
                            for n, u in enumerate(group, 1)])
    assert np.all(kappa > 0.) and np.sum(kappa == kappa[1]) == 13
    # Actual species smears are sum and difference of both combinations.
    W = np.block([[V, V], [V, -V]])/sqrt(2.)
    assert np.linalg.matrix_rank(W) == 40
    orbit = [W*np.exp(1j*s*kappa) for s in np.linspace(-2.4, 2.4, 19)]
    A = np.vstack(orbit)
    A = np.hstack([A.real, A.imag])
    sv = np.linalg.svd(A, compute_uv=False)
    assert sv[-1]/sv[0] > 1.e-6
    assert np.linalg.matrix_rank(A) == 120
    print("D4-D5: 20 caps in one ball, 4 shells, coincident multiplicity 13, "
          "real span 40 -> 120, min/max %.3g" % (sv[-1]/sv[0]))


def phase_state(r, t):
    # A normalised one-particle subspace of one pair of modes.
    a = r*np.exp(-1j*t)
    return np.array([[1., a], [a.conjugate(), 1.]])/2.


def f_instruments():
    I = np.eye(2)
    X = np.array([[0., 1.], [1., 0.]])
    P = (I+X)/2.
    # Rounded, deliberately visible occupations. These are not the
    # numerical input of E5 or its probability certificate.
    x, y = .52, .11
    Xp, Yp = x/(1+x), y/(1+y)
    r = (Xp-Yp)/(Xp+Yp)
    zero, half = phase_state(r, 0.), phase_state(r, pi)
    check("F pair", dist(zero, half), r)
    check("F pair", tr(P@(zero-half)), r)
    for rho in [zero, half]:
        check("F pair", P@rho@P+(I-P)@rho@(I-P), rho)

    # A nonconstant central effect Z, and an actual report M which
    # fails to commute with the candidate states.  The channel keeps
    # a qubit unchanged, measures an auxiliary and then replaces it.
    # A block label is dephased. Each block has its own auxiliary state.
    J = np.eye(2)
    a0 = J[:, 0]
    a1 = J[:, 1]
    sectors = [np.outer(a0,a0), np.outer(a1,a1)]
    weights = (.43, .57)
    taus = [np.array([[.5, .15], [.15, .5]]),
            np.array([[.35, -.08], [-.08, .65]])]
    # Use a non-diagonal density in each sector, and a common readout
    # in the auxiliary computational basis.
    ops = [[], []]
    for i, tau in enumerate(taus):
        values, vectors = np.linalg.eigh(tau)
        for result in (0, 1):
            for k in range(2):
                T = np.sqrt(values[k])*np.outer(vectors[:, k], J[:, result])
                ops[result].append(np.kron(sectors[i], np.kron(I,T)))
    kraus = sum(ops, [])
    M = sum(adj(K)@K for K in ops[0])
    check("F TP", sum(adj(K)@K for K in kraus), np.eye(8))

    def heis(B):
        return sum(adj(K)@B@K for K in kraus)

    Z = heis(M)
    check("F central", heis(Z), Z)
    check("F central", Z, np.kron(np.diag([t[0,0] for t in taus]), np.eye(4)))
    assert np.linalg.norm(M-Z) > .1
    prev = None
    for phi in np.linspace(0.,2*pi,33):
        rho = phase_state(r,phi)
        check("F disturbance", dist(P@rho@P+(I-P)@rho@(I-P),rho), r*abs(sin(phi))/2)
        check("F signal", tr(P@rho), .5*(1+r*cos(phi)))
        both = sum(weights[j]*np.kron(sectors[j], np.kron(phase_state(r,(j+1)*phi),taus[j]))
                   for j in range(2))
        check("F invariance", sum(K@both@adj(K) for K in kraus),both)
        assert np.linalg.norm(comm(M,both)) > .01
        check("F central", comm(Z,both), 0.)
        check("F central", tr(M@both), tr(Z@both))
        prob, spectrum = tr(M@both), np.linalg.eigvalsh(both)
        if prev is not None:
            check("F constant", prob, prev[0])
            check("F isospectral", spectrum, prev[1])
        prev = prob, spectrum
    # May learn a parameter by protecting a connected but non-isospectral family.
    for a in (.2,.4,.6,.8):
        diag = np.diag([a,1.-a])
        check("F nonisospectral",sum(Pi@diag@Pi for Pi in sectors),diag)
        check("F nonisospectral", tr(sectors[0]@diag),a)
    print("F1-F5: 33 phases, two-state readout versus all phases, "
          "8-dimensional reset channel and unequal spectra")


def g_entry():
    # Full two-mode statistics compressed by the exact partition
    # {|10>, |01>, other}; spectator modes are traced out. Equality
    # of the two one-particle weights uses G3, not a degeneracy test
    # against a rounded tolerance.
    r = 1./4096
    b2, b3 = r-c(2), r-c(3)
    assert max(abs(c(2)), abs(c(3))) < r/2
    plus = np.array([1.,1.,0.])/sqrt(2.)
    minus = np.array([1.,-1.,0.])/sqrt(2.)
    P = np.outer(plus,plus)
    R = np.outer(minus,minus)
    S = np.diag([0.,0.,1.])
    assert np.linalg.norm(comm(P,np.diag([2.,3.,0.]))) > .5
    for shift in (0.,-1.e-5,1.e-5,1.e-7,1.e-9):
        m, n = b2+shift, b3-8.*shift/27.
        check("G budget", 8*m+27*n,8*b2+27*b3)
        assert m > abs(c(2)) and n > abs(c(3))
        a, b = m+c(2), n+c(3)
        x, y = a/(1.+a), b/(1.+b)
        pa, pb = (1.-x)*(1.-y)*np.array([x,y])
        rho = np.diag([pa,pb,1.-pa-pb])
        accept = P@rho@P
        weight = tr(accept)
        if shift == 0.:
            check("G equal", pa, r/(1+r)**3)
            check("G equal", comm(P,rho),0.)
        else:
            assert np.linalg.norm(comm(P,rho)) > 1.e-11
        after = accept+R@rho@R+S@rho@S
        check("G disturbance",dist(rho,after),abs(pa-pb)/2)
        check("G weight",weight,(pa+pb)/2)
        branch = accept/weight
        for t in np.linspace(0.,2*pi,49):
            U = np.diag(np.exp(-1j*t*np.array([2.,3.,0.])))
            check("G stable",tr(P@U@rho@adj(U)), weight)
            check("G transfer",tr(P@U@branch@adj(U)), cos(t/2)**2)
            check("G transfer",tr(R@U@branch@adj(U)), sin(t/2)**2)
    print("G3-G4,G7: equal weight %.9g, 5 budget-preserving settings, "
          "245 one-particle transfers" % (r/(1+r)**3,))


def random_unitary(n,rng):
    A = rng.normal(size=(n,n))+1j*rng.normal(size=(n,n))
    return np.linalg.qr(A)[0]


def unitary_action(B,Q,s):
    U = (B*np.exp(1j*s*Q))@adj(B)
    return U


def i_random(rng):
    tests = 0
    tangent = 0.
    for n in (2,3,5,8,14):
        for rep in range(45):
            A = random_unitary(n,rng)
            weights = rng.exponential(size=n)
            if rep%4 == 0:
                weights[1:] = 0.
            weights /= weights.sum()
            rho = (A*weights)@adj(A)
            V = random_unitary(n,rng)
            angles = rng.uniform(0.,pi/2,n)
            if rep%5 == 0:
                angles[::2],angles[1::2] = 0.,pi/2
            elif rep%5 == 1:
                angles[:] = .3
            elif rep%5 == 2:
                angles = pi/4+1.e-3*(angles-pi/4)
            val = np.cos(angles)**2
            M = (V*val)@adj(V)
            K = (V*np.cos(angles))@adj(V)
            L = (V*np.sin(angles))@adj(V)
            phi = K@rho@K+L@rho@L
            delta = dist(phi,rho)
            double = comm(M,comm(M,rho))
            ar, ac = angles[:,None],angles[None,:]
            schur = np.sin(ar+ac)**2*(1.+np.cos(ar-ac))
            check("I2 identity",double,V@(schur*(adj(V)@(rho-phi)@V))@adj(V))
            leq("I2 bound",trace_norm(double),4*delta)
            if delta>1.e-10:
                tangent = max(tangent,trace_norm(double)/(4*delta))
            # Independently test first derivatives and the energy
            # projection sum with gaps and coincident levels.
            energies = rng.integers(0,12,size=n)
            energies[0] = 0
            energies[1] = 8
            B = random_unitary(n,rng)
            H = (B*energies)@adj(B)
            qs = [(B*(energies>=k))@adj(B) for k in range(1,int(max(energies))+1)]
            check("I3 layer cake",sum(qs),H)
            C = sum(sqrt(max(0.,tr(Q@rho))) for Q in qs)
            deriv = tr(-1j*M@comm(H,rho))
            check("I3 sum",deriv,sum(tr(1j*Q@comm(M,rho)) for Q in qs))
            leq("I3 aggregate",abs(deriv),sqrt(8*delta)*C)

            def prob(t):
                U = unitary_action(B,energies,-t)
                return tr(M@U@rho@adj(U))

            h = 1.e-3
            fd = (prob(-2*h)-8*prob(-h)+8*prob(h)-prob(2*h))/(12*h)
            check("I3 derivative",deriv,fd,2.e-8)
            random_Q = random_unitary(n,rng)[:, :1+rep%(n-1)]
            for Q in [random_Q@adj(random_Q),np.eye(n)-np.outer(A[:,0],A[:,0].conj())]+qs:
                f0 = tr(Q@rho)
                first = tr(1j*Q@comm(M,rho))
                leq("I3 squared bound", first**2,8*delta*max(f0,0.))
                if delta > 1.e-10:
                    # Verify the global curvature bound and its
                    # tangent quadratic at the predicted minimum.
                    z = -first/(4*delta)
                    U = unitary_action(V,val,z)
                    f = tr(Q@U@rho@adj(U))
                    leq("I3 global tangent", f, f0+z*first+2*delta*z*z)
                    leq("I3 curvature",abs(tr(Q@U@double@adj(U))),4*delta)
                tests += 1
    print("I2-I3: 225 random inputs, %d projection probes, max double-commutator "
          "ratio %.6f" % (tests,tangent))


def i_weak():
    # A controlled full-orbit example, not just an estimate of a
    # supremum over a mesh. r=1 saturates the disturbance limit at pi/2.
    I = np.eye(2)
    X = np.array([[0.,1.],[1.,0.]])
    P = (I+X)/2
    N = I-P
    for r in (.27, .89, 1.):
        rho = phase_state(r,0.)
        half = phase_state(r,pi)
        D = dist(rho,half)
        check("I4 Helstrom", tr(P@(rho-half)),D)
        for delta in (0., 1.e-9,1.e-7,.0001,.016,.1,.4,.5):
            s = 2*sqrt(delta*(1-delta))
            M = (I+s*X)/2
            A = sqrt((1+s)/2)*P+sqrt((1-s)/2)*N
            B = sqrt((1+s)/2)*N+sqrt((1-s)/2)*P
            check("I4 square",A@A,M)
            check("I4 square",B@B,I-M)
            check("I4 gain", tr(M@(rho-half)),s*D)
            C = sqrt(.5)
            leq("I4 upper", s*D, min(D,pi*C*sqrt(8*delta)))
            for t in np.linspace(0,2*pi,65):
                state = phase_state(r,t)
                post = A@state@A+B@state@B
                check("I4 channel",post,(1.-delta)*state+delta*X@state@X)
                check("I4 all phases",dist(state,post),delta*r*abs(sin(t)))
                leq("I4 bound",dist(state,post),delta)
    print("I4: 3 orbit radii, 8 tolerances, 1560 weak-read checks")


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    print("seed",SEED)
    d_local_modes(rng)
    f_instruments()
    g_entry()
    i_random(rng)
    i_weak()
    print("absolute max %.3g, excluding finite differences %.3g"
          % (max(MAX.values()),max(v for k,v in MAX.items() if k!="I3 derivative")))
    print("Samples only. No numerical verdict on the infinite-dimensional algebra or Baire genericity.")
