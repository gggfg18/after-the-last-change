"""Finite checks for D2-D8. No infinite time extrapolation by integration.

Test the directions of the moving error boundaries with conservative
norm bounds at sample x,d, including a vertical perturbation and the
optional C9 source. Then test an independent scalar instance of the
inverse-flow estimate and the need to adjust the initial data.
"""
from math import cos, sin, sqrt, exp, expm1, log, pi
from scipy.integrate import quad, solve_ivp


def data(x, a, radial):
    # H5 family D(x)=x^a, x_*=1, with the simple G example at a=0.
    J = 1+(log(x) if a == 1 else expm1((1-a)*log(x))/(1-a))
    b = 1/(x**a*J)
    bp = b*(-a/x-b)
    bpp = b*((a/x+b)**2 + a/x**2-bp)
    assert b*x <= 1+1.e-13 and 1 <= J <= x*(1+1.e-13)
    if radial == 0:
        assert a == 0
        K, logKp = x*x, 2/x
    else:
        K = x*x/b
        logKp = 2/x-bp/b
        if radial == 2:
            K *= exp(sqrt(x))
            logKp += .5/sqrt(x)
    return b, bp, bpp, K, logKp, log(J)


def barrier(x, d, a, radial):
    # U_r / w = K*B. All derivatives are evaluated at fixed angle.
    b, bp, bpp, K, logKp, Phi = data(x,a,radial)
    sn, cs = sin(-d*b), cos(d*b)
    P = .25*b*b + 2*sin(-d*b/2)**2
    Px = .5*b*bp-b*sn
    B = P-.5*b*bp+b*sn
    Bx = Px-.5*(bp*bp+b*bpp)+bp*sn-b*b*cs
    # Bound Frobenius norm of Cartesian Hessian / w for rho=1+r>=1
    # by absolute row sums combined, avoiding a radial quadrature.
    rr = K*K*abs((1-logKp)*B-Bx)
    rt = K*abs(sn+b*cs)+abs(sn)
    tt = abs(cs)+K*abs(B)
    Hess = rr+2*rt+tt
    grad = K*abs(B)+abs(sn)
    # All velocity, force and clock factors are scaled to avoid losing
    # the w^(3/2) term by subtractive cancellation.
    w = exp(-x)
    root = exp(-x/2)
    h,M,C = .15,1.35,1.e3
    yl,yu = 1/(3*M),1/(3*h)
    vmax = yu*grad+root                         # |v| / w
    dxmax = K*vmax*w                           # |dx/ds|
    dtheta_min = -yl*sn/(1+1/x)**2-root        # theta' / w
    dtheta_max = -yu*sn+root
    assert dtheta_min > 0.
    # Upper bounds for the three logarithmic derivatives at equality
    # with |sigma|<=w^(3/2), |R|<=w^(3/2), T_u<=w^2. We include both
    # |B|<=C |sigma| (|v|+|sigma|) and the optional C9 O(T_u) source.
    r_up = -3*h+1.5*dxmax+yu*root*Hess*vmax+C*w*(vmax+root)+C*root
    sigma_up = -3*h+1.5*dxmax+C*vmax*w+C*root
    t_up = -6*h+2*dxmax
    dmargin = 1.
    if d in (.125,.5):
        sign = 1. if d == .125 else -1.
        assert B*sign > 0
        dxmin = yl*K*K*sign*B-K*root
        dmargin = ((1-d*bp/b)*dxmin-dtheta_max/b)/(yl*(K*b)**2)
    # D6: the w^(3/2) vertical error divided by theta' is small.
    vartheta = Phi-d*b
    assert root/dtheta_min <= exp(-exp(vartheta)/3)
    if radial == 2:
        assert root/dtheta_min + exp(-sqrt(x))/x <= exp(-exp(vartheta/2))
    return (-r_up,-sigma_up,-t_up,dtheta_min/b,dmargin)


def all_barriers():
    n=0
    margins=[float('inf')]*5
    for m in (0,1,2):
        for a in ((0.,) if not m else (0.,.5,1.)):
            for x in (200.,260.,375.,510.,600.):
                for d in (.125,.17,.24,.292893,.33,.4,.5):
                    row=barrier(x,d,a,m)
                    n+=1
                    margins=[min(p,q) for p,q in zip(margins,row)]
    assert min(margins) > .02, margins
    print('D2-7: norm bounds at %d samples, min margins for R/sigma/T_u/theta/d'%n,
          ' '.join('%.6g'%p for p in margins))


def inverse_flow():
    # Scalar test of D8 on a bounded interval in z, extend the linear
    # law smoothly outside it. t=angle-theta_0, A=exp(theta_0/2).
    # Actual z'=-k z+exp[-A(exp(t/2)-1)]. The ideal system has no forcing.
    # Undo its homogeneous flow to compare both the integral and the
    # denominator A/2-k in the inverse bound; do not amplify rounding
    # errors by an unbounded backwards numerical integration.
    worst=0.
    for k,A in ((.5,6.),(4.,17.),(7.,40.),(32.,100.)):
        def defect(t):
            return exp(-A*expm1(t/2))
        def rhs(t,state):
            return (-k*state[0]+defect(t),)
        gain = quad(lambda u: exp(k*u-A*expm1(u/2)),0,8,epsabs=1.e-14,epsrel=2.e-13)[0]
        assert 0 < gain < 1/(A/2-k)
        # Choose the initial datum so the effective ideal start is 0.
        # On the chosen finite sample compare to an independent formula.
        points=[0.,1/A,2/A,4/A,7/A]
        out=solve_ivp(rhs,[0,points[-1]],[-gain],method='DOP853',
                      atol=1.e-15,rtol=2.e-13,t_eval=points,max_step=.002)
        assert out.success
        for u,v in zip(out.t,out.y[0]):
            tail=quad(lambda t: exp(k*(t-u)-A*expm1(t/2)),u,8,
                      epsabs=1.e-14,epsrel=2.e-13)[0]
            upper=defect(u)/(.5*A*exp(u/2)-k)
            assert -upper-1.e-13 < v < 0
            worst=max(worst,abs(tail+v))
    assert worst<1.e-12, worst
    # D6: small summable one-period errors need not remain small
    # when every period amplifies the effect of earlier deviations.
    eps, x = 1.e-7, 0.
    for n in range(24):
        x = 2*x + eps*exp(-2*pi*n)
    assert .8<x<1 and eps/(1-exp(-2*pi)) < 1.01e-7
    print('D6-8: adjusted-start inverse residual %.3g; 24-step unadjusted drift %.6g'%(worst,x))


if __name__=='__main__':
    all_barriers()
    inverse_flow()
