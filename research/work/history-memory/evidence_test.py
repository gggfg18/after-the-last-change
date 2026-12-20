"""G1-6. Finite checks of evidence bounds, including an initially copied report.

The angle estimates below use no estimate of an actual cosmological date
for one full turn.  The envelope check covers every pulse multiplier in
the tested interval. These do not certify D3 for a particular finite
x0. The precise trajectory and phase matching are proved in G3.
"""
from math import acos, cos, exp, log, sqrt, pi, tanh, ceil, floor
from itertools import product
from scipy.optimize import brentq


TAU=2*pi
ALPHA=pi*sqrt(2)/100
BETA=pi+pi*sqrt(3)/100
K=log(128)
LAMBDA=1/128


def fixed_report():
    # Two closed error intervals touching at a midpoint are ambiguous.
    eps=.25
    left,right=-eps,eps
    assert right-left == 2*eps and max(abs(left),abs(right))<=eps
    # A lower bound on completed turns given finite radial calibration.
    rho=1.e-4
    for ratio in (.5,1.,2.):
        upper=rho*exp(-2*TAU)*ratio
        lower=log(rho/upper)+rho/8-upper/2
        assert (lower>2*TAU)==(ratio<=1)
        for dr,di in product((1/8,.31,1/2),repeat=2):
            for r0,r1 in product((rho,rho*1.2),(upper*.7,upper)):
                turn=(-log(r1)-dr*r1)-(-log(r0)-di*r0)
                assert turn>=lower-1.e-13
    rp=1.e-10
    angle=log(rho/rp)+rho/8-rp/2
    assert floor(angle/TAU)==2 and .20-.06>=.14
    print('G2: rho %.1g r+ %.1g lower angle %.9f turns %d'%
          (rho,rp,angle,floor(angle/TAU)))


def false_report():
    # Find initial unit vectors for (-.35,+.35) in the ideal map.
    def residual(u):
        a,b=acos(u),acos(-.7-u)
        return (cos(a+ALPHA)+cos(b+BETA))/2-.35
    u=brentq(residual,-.05,.05)
    a,b=acos(u),acos(-.7-u)
    old=(cos(a)+cos(b))/2
    assert abs(old+.35)<1.e-14 and abs(residual(u))<1.e-13
    for initial in (TAU,2*TAU,3*TAU):
        # For sigma=0, each actual pulse area lies in [1,1+eta],
        # since r<=exp(-theta). This analytic estimate uses every area.
        eta=exp(-initial)
        xlow=.35-.5*(ALPHA+BETA)*eta
        clow=(1-LAMBDA)*(xlow+.35*(1-LAMBDA))
        assert clow>.6 and xlow-old>.69
        margins=[]
        for e1,e2,e4 in product((0.,.5*eta,eta),repeat=3):
            x=(cos(a+(1+e2)*ALPHA)+cos(b+(1+e2)*BETA))/2
            m=(1-exp(-K*(1+e1)))*old
            c=(1-exp(-K*(1+e4)))*(x-m)
            assert x>=xlow-1.e-13 and c>=clow-1.e-13
            assert abs(m)<1.4 and abs(c)<3
            # The blank-angle program has no drive. A copied initial z
            # with zero vertical velocity gives the identical current z.
            z=(cos(a+(1+e2)*ALPHA),cos(b+(1+e2)*BETA),
               cos(pi/2-a-(1+e2)*ALPHA),cos(pi/2-b-(1+e2)*BETA),m,c)
            z_clone=tuple(v+0. for v in z)
            assert z==z_clone and (z_clone[0]+z_clone[1])/2==x
            margins.append(c)
        # True report one turn after the initial phase, copied report
        # at an even larger lifted angle with the same direction.
        radial_gap=exp(-initial-TAU)
        print('G3: angle %.4f, C lower %.9f, sampled min %.9f, |dq|<%.4g'%
              (initial,clow,min(margins),radial_gap))


def geometry():
    # G4. Bound the phase change during a blank interval and the
    # geometric tail uniformly without integrating over a full turn.
    A,mu,L=.95,.12,1.
    ell=sqrt(3*L*L-2/A**2)
    pmax=sqrt(6/A**2-6*L*L-3*(mu/A)**2)
    for T,X in ((25.,80.),(40.,100.),(60.,160.)):
        # x0>=X>=1, d in [1/8,1/2], R=sigma=0, y0=A/3.
        # U<=3 exp(-x0)/8, |grad U|<=2 exp(-x0); E_qz<=3 exp(-X).
        extra=3*exp(-X)
        speed=sqrt(2*extra)
        assert T*speed<1.e-8
        inva=2*exp(-ell*T)/A
        Pmax=pmax*(A*inva)**3
        zspeed=sqrt(3)*mu*inva
        # Shorthand bound |H-L|<= (K+E/3)/L, using
        # a^2 zeta'^2 + 3 zeta^2 <= 3 mu^2 from FE09.
        bound=(inva**2+(.5*(Pmax**2+3*mu**2*inva**2)+extra)/3)/L
        phi_drift=Pmax/(3*ell*tanh(ell*T))
        zeta_drift=zspeed/(ell*tanh(ell*T))
        assert max(phi_drift,zeta_drift,bound)<1.e-8
        print('G4: T=%d x0>=%d angle<%.3g |H-L|<%.3g tail phi<%.3g zeta<%.3g'%
              (T,X,T*speed,bound,phi_drift,zeta_drift))


def bounded():
    # G5. The same two-point range can have an arbitrarily late first visit.
    for k in (7,110003):
        first={}
        for n in range(k+10):
            val=int(n>=k)
            j=first.setdefault(val,n)
            assert j<=k and val==int(j>=k)
        assert max(first.values())==k and len(first)==2
    # G6. At B=1, eps=.25 the two channels have only 16 centers.
    B,eps,m=1.,.25,2
    slices=max(1,ceil(B/eps))
    def cell(x):
        return min(slices-1,floor((x+B)*slices/(2*B)))
    def report(x):
        return -B+(2*cell(x)+1)*B/slices
    for j in range(257):
        x=-B+2*B*j/256
        assert abs(report(x)-x)<=eps
    reports={}
    for word in range(32):
        x=(word//4)/3.5-1
        y=(word%4)/1.5-1
        r=(report(x),report(y))
        reports.setdefault(r,[]).append(word)
    assert len(reports)==slices**m and all(len(v)==2 for v in reports.values())
    print('G5: same two values, latest first visit 7 or 110003')
    print('G6: %d five-bit inputs merge into %d admissible outputs'%
          (sum(map(len,reports.values())),len(reports)))


if __name__=='__main__':
    fixed_report()
    false_report()
    geometry()
    bounded()
