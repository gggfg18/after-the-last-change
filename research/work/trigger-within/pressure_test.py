"""Independent checks of RV01-03 and the local pressure response.

Run python -B -W error work/trigger-within/pressure_test.py.
Standard library only. The ODE state is (a,a'), not (log a,H). The finite
runs evaluate the nonlinear acceleration, without using its derivatives.
The scaled variables are changes divided by the signed amplitude. Decimal
arithmetic resolves the tiny nonlinear corrections. No file I/O.
"""
from decimal import Decimal as D, getcontext
from math import pi, cos
from itertools import combinations

getcontext().prec = 150
ZERO, ONE, TWO = map(D, (0, 1, 2))
PI = D("3.141592653589793238462643383279502884197169399375105820974944592"
       "307816406286208998628034825342117067982148086513282306647093844609550582231725359408")
A = 2 / (2880 * PI**2)                 # two fields
C = ONE / (4 * PI**2)
D0 = D("1.5") - 3*A - C
s0 = -ONE/11
centers = tuple(map(D, ("-.085", "-.065", "-.045")))
width = D(".005")


def geometry(s):
    """Return a_c, a'_c, X_c, Y_c, Q_f on the prescribed reaction path."""
    if not s or 1/(s*s) > 500:
        # Omitted |Y_c| < 4*500**3*exp(-500) < 1e-207.
        return ONE, ZERO, ONE, ZERO, ZERO
    L = -1/s
    e = (-L*L).exp()
    a = (-e).exp()
    H = 2*L**3*e
    X = H*H + 1/(a*a)
    Y = (6*L**4-4*L**6)*e + H*H
    Q = 2*(1-X-Y)+4*A*X*Y
    return a, a*H, X, Y, Q


a0, v0, X0, Y0, Q0 = geometry(s0)


def energy(a, v, Q):
    """Constraint solution for sigma+z^2, and a check of positive enthalpy."""
    X = (1+v*v)/(a*a)
    rho = 3*X-D("1.5")-3*A*X*X-C/a**4
    assert 4*rho/3+Q > 1 and 1-2*A*X > D(".99")
    S = ((rho+3*Q/4)*a**4/D0).ln()
    assert abs(D0*S.exp()/a**4-3*Q/4-rho) < D("1e-140")
    return S


def check_stress():
    for L in map(D, (11, 12, 13, 15, 17)):
        a, v, X, Y, Q = geometry(-1/L)
        rho_q = 3*A*X*X+C/a**4
        P_q = rho_q/3-4*A*X*Y
        rho_f = 3*X-D("1.5")-rho_q
        # Spatial Einstein equation, independently of the trace equation.
        space = 2*Y+X+rho_f/3+P_q-D("1.5")
        before = space+2*(1-X-Y)
        assert Y < 0 and before > 0
        assert abs(before+4*A*X*Y) < D("1e-142")
        assert abs(space+Q) < D("1e-142")
        assert energy(a, v, Q).is_finite()
    # A finite excursion, not necessarily on the target orbit.
    for a, v, Q in [(D(".99"), D("-.01"), D(".03")),
                    (D("1.03"), D(".04"), D("-.012"))]:
        H = v/a
        X = (1+v*v)/(a*a)
        Y = (1-Q/2-X)/(1-2*A*X)
        Xp = 2*H*(Y-X)
        Jp = 3*a**4*(4*H*(X-A*X*X-D(".5"))+(1-2*A*X)*Xp)
        assert abs(Jp+3*a**4*H*Q) < D("1e-140")
        W = 4*(3*X-D("1.5")-3*A*X*X-C/a**4)/3+Q
        rho_p = 3*(1-2*A*X)*Xp+4*H*C/a**4
        assert abs(rho_p+3*H*W) < D("1e-140")
    print("RV01 5 pressure substitutions, two off-orbit energy and fluid checks")


def gauss(n):
    """Gauss collocation tableau on [0,1], generated at working precision."""
    nodes = []
    for i in range(1, n+1):
        x = D(str(-cos(pi*(i-.25)/(n+.5))))
        for _ in range(10):
            p, q = ONE, x
            for j in range(2, n+1):
                p, q = q, ((2*j-1)*x*q-(j-1)*p)/j
            dx = q*(x*x-1)/(n*(x*q-p))
            x -= dx
            if abs(dx) < D("1e-140"):
                break
        nodes.append((x+1)/2)
    # Integrate each Lagrange basis polynomial from 0 to each node and to 1.
    polys = []
    for x in nodes:
        co = [ONE]
        for y in nodes:
            if x == y:
                continue
            co = [(b-a*y)/(x-y) for a,b in zip(co+[ZERO],[ZERO]+co)]
        polys.append([c/(i+1) for i,c in enumerate(co)])
    rows = []
    for t in nodes+[ONE]:
        rows.append(tuple(sum(c*t**(i+1) for i,c in enumerate(col)) for col in polys))
    for i in range(2*n):
        assert abs(sum(b*x**i for b,x in zip(rows[-1],nodes))-ONE/(i+1)) < D("1e-135")
    return nodes, rows[:-1], rows[-1]


nodes, tableau, weights = gauss(8)


def pulse(s):
    for i,c in enumerate(centers):
        x = (s-c)/width
        if abs(x) < 1:
            return i, (1-1/(1-x*x)).exp()
    return 0, ZERO


def grid(sub):
    edges = [s0] + [c+x for c in centers for x in (-width,width)] + [ZERO]
    result = []
    for j,(lo,hi) in enumerate(zip(edges,edges[1:])):
        n = sub if j%2 else (5 if j==0 else 4)
        # Put more panels at the edges of each smooth compact pulse.
        x = [D(i)/n for i in range(n+1)]
        if j%2:
            x = [u*u*(3-2*u) for u in x]
        for k in range(n):
            h = (hi-lo)*(x[k+1]-x[k])
            times = [lo+(hi-lo)*x[k]+h*t for t in nodes]
            result.append((h, [(*geometry(s), *pulse(s)) for s in times]))
    return result


def dot(u, v):
    return sum((x*y for x,y in zip(u,v)), ZERO)


def propagate(mesh, initial, shape=(ZERO,ZERO,ZERO), eps=ZERO):
    """At eps=0 integrate the exact tangent system, otherwise the full secant."""
    da, dv = initial
    for h, row in mesh:
        # Eliminate stage velocities of the implicit Gauss method by iteration.
        src = [amp*shape[j] for *_,j,amp in row]
        def accel(r, w, data, bump):
            ac, vc, Xc, Yc, Qc, _, _ = data
            if eps:
                a = ac+eps*r
                v = vc+eps*w
                X = (1+v*v)/(a*a)
                Y = (1-X-(Qc+eps*bump)/2)/(1-2*A*X)
                return (a*Y-ac*Yc)/eps
            # Differentiate a''=aY with X=(1+v^2)/a^2.
            dX = 2*(vc*w-Xc*ac*r)/(ac*ac)
            return Yc*r-ac*((1-2*A*Yc)*dX+bump/2)/(1-2*A*Xc)
        acc = [ZERO]*len(row)
        for iteration in range(32):
            vs = [dv+h*dot(t,acc) for t in tableau]
            rs = [da+h*dot(t,vs) for t in tableau]
            new = [accel(*args) for args in zip(rs,vs,row,src)]
            err = max(abs(x-y) for x,y in zip(new,acc))
            acc = new
            if err < D("1e-71"):
                break
        else:
            raise ArithmeticError("Gauss stage iteration did not converge")
        da += h*dot(weights,vs)
        dv += h*dot(weights,acc)
    return da, dv


def size(v):
    return max(map(abs,v))


def diff(v,w):
    return tuple(a-b for a,b in zip(v,w))


def det(v,w):
    return v[0]*w[1]-v[1]*w[0]


def check_initial(mesh):
    # Tangents of (a,a') with respect to (ln a_0,H_0); endpoint a=1,v=0.
    first = propagate(mesh,(a0,v0))
    second = propagate(mesh,(ZERO,a0))
    J = det(first,second)
    expected = a0**4*(1-2*A*X0)/(1-2*A)
    assert all(x>0 for x in first+second)
    assert 0 < J < 1 and abs(J-expected) < D("1e-64")
    back = [(-h,row[::-1]) for h,row in mesh[::-1]]
    assert size(diff(propagate(back,second),(ZERO,a0))) < D("1e-68")
    print("RV02 det(d[ln a,H]_end/d[ln a,H]_start)-1 = %.8e" % (J-1))
    print("RV03 tangent wrt H_0 = %.14f, %.14f" % second)
    for eps in map(D, ("-1e-52","-1e-60","1e-52")):
        v = v0+a0*eps
        assert v > 0
        ds = energy(a0,v,Q0)-energy(a0,v0,Q0)
        assert ds*eps > 0
        da, dv = propagate(mesh,(ZERO,a0),eps=eps)
        a, v = 1+eps*da, eps*dv
        energy(a,v,ZERO)
        out = (a.ln()/eps,v/(a*eps))
        error = size(diff(out,second))
        assert abs(eps)*D(".01") < error < abs(eps)*10
        assert (a-1)*eps > 0 and v*eps > 0
        print("  dH_0=%+.0e dSigma_0=%+.5e max secant error=%.3e" % (eps,ds,error))


def response(mesh):
    return [propagate(mesh,(ZERO,ZERO),tuple(D(int(i==j)) for j in range(3)))
            for i in range(3)]


def tangent_null(cols):
    a,b,c = cols
    return [det(b,c)/det(a,b),-det(a,c)/det(a,b),ONE]


def check_pulses(mesh, cols, coarse_r):
    # Compact supports in -0.09..-0.04, hence in 11 < L <= 25.
    eps = D("1e-52")
    cmax = 5*eps
    assert cmax*8*D(49).exp()/(width*121) < D("1e-25")
    for i,col in enumerate(cols):
        assert all(x<0 for x in col)
        print("  pulse %d: %.11e, %.11e" % (i+1,*col))
    for i,j in combinations(range(3),2):
        d = det(cols[i],cols[j])
        assert d > 0
        print("  ordered determinant %d,%d = %.11e" % (i+1,j+1,d))
    a,b,c = cols
    # Null direction in the linearized three-pulse endpoint map.
    n = tangent_null(cols)
    assert 0 < n[0] < 2 and -3 < n[1] < -1
    assert size([dot(row,n) for row in zip(*cols)]) < D("1e-135")
    # Finite perturbations do not hit exactly. Apply one Jacobian correction.
    def trial(shape):
        for x in shape:
            assert abs(x)*eps < cmax
        return propagate(mesh,(ZERO,ZERO),shape,eps)
    single = trial([ONE,ZERO,ZERO])
    assert size(diff(single,a)) < D("1e-55")
    r = trial(n)
    assert D("1e-64") < size(r) < D("1e-55")
    # Recalculate each mesh's own null direction. Otherwise linear mesh
    # error would swamp the quadratic term in this tiny finite experiment.
    change = size(diff(r,coarse_r))/size(r)
    assert change < D("1e-10")
    fix = [det(r,b)/det(a,b),det(a,r)/det(a,b),ZERO]
    rem = trial(diff(n,fix))
    assert size(rem) < D("1e-72")
    print("  null direction (%.12f, %.12f, 1)" % tuple(n[:2]))
    print("  relative refinement change in scaled residual %.3e" % change)
    print("  eps=1e-52, scaled residual before/after one correction %.3e / %.3e"
          % (size(r),size(rem)))


if __name__ == "__main__":
    check_stress()
    fine = grid(48)
    check_initial(fine)
    cols = response(fine)
    coarse_mesh = grid(24)
    coarse = response(coarse_mesh)
    coarse_r = propagate(coarse_mesh,(ZERO,ZERO),tangent_null(coarse),D("1e-52"))
    print("pulse mesh refinement, max column change %.3e" %
          max(size(diff(x,y)) for x,y in zip(coarse,cols)))
    assert max(size(diff(x,y)) for x,y in zip(coarse,cols)) < D("1e-16")
    check_pulses(fine,cols,coarse_r)
    print("Passed. Finite-grid checks, not proofs of continuous controllability.")
