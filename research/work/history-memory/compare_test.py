"""E3-E6. Pulse integration, a square of input pairs, a single long record.

Times below are phase angles.  A small summable excess in each pulse is
a synthetic error test only.  We do not integrate a cosmology for 46,000
revolutions or claim that the perturbed physical solution hits these
particular sample numbers.
"""
from math import pi, cos, sin, sqrt, log, exp, expm1, acos
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

TAU=2*pi
ALPHA=pi*sqrt(2)/100
BETA=pi+pi*sqrt(3)/100
K=log(128.)
L=1/128
WIDTH=pi/8
CENTERS=[(2*i+1)*pi/4 for i in range(4)]


def bump(u):
    return exp(1-1/(1-u*u)) if abs(u)<1 else 0.


def integral(f):
    return quad(f,-1.,1.,epsabs=2.e-14,epsrel=2.e-14)[0]


Z=integral(bump)
EXTRA=integral(lambda u:bump(u)*exp(-WIDTH*u))/Z
WEIGHTS=np.exp(-np.array(CENTERS))*EXTRA


def gate(t,center):
    return bump((t-center)/WIDTH)/(WIDTH*Z)


def source(a,b):
    return (cos(a)+cos(b))/2


def desired_pair(old,current):
    # The two branches in [0,pi] are sufficient on this square.
    def residual(u):
        return source(acos(u)+ALPHA,acos(2*old-u)+BETA)-current
    left,right=old+current-.05,old+current+.05
    assert residual(left)<0<residual(right)
    u=brentq(residual,left,right,xtol=1.e-15)
    return acos(u),acos(2*old-u)


def step(a,b,m,c,eps):
    # The exact pulse map here includes a factor 1+eps*e^{-t} on this turn.
    f1,f2,f3,f4=1+eps*WEIGHTS
    l1,l3,l4=exp(-K*f1),exp(-K*f3),exp(-K*f4)
    x=source(a,b)
    m=l1*m+(1-l1)*x
    a,b=a+ALPHA*f2,b+BETA*f2
    x1=source(a,b)
    c=l3*l4*c+(1-l4)*(x1-m)
    return a,b,m,c


def as_vector(a,b,m,c):
    return np.array([cos(a),sin(a),cos(b),sin(b),m,c])


def integrate(a,b,m,c,eps):
    def rhs(t,y):
        u,v,p,q,m,c=y
        x=.5*(u/sqrt(u*u+v*v)+p/sqrt(p*p+q*q))
        g1,g2,g3,g4=(gate(t,r) for r in CENTERS)
        return (1+eps*exp(-t))*np.array([-ALPHA*g2*v,ALPHA*g2*u,
                    -BETA*g2*q,BETA*g2*p,K*g1*(x-m),K*(g4*(x-m-c)-g3*c)])
    y0=as_vector(a,b,m,c)
    sol=solve_ivp(rhs,(0,TAU),y0,method='DOP853',max_step=.047,
                  atol=8.e-14,rtol=3.e-13)
    assert sol.success
    for offset in (0,2):
        norm=np.hypot(sol.y[offset],sol.y[offset+1])
        assert np.max(abs(norm-1))<1.e-10
    assert np.max(abs(sol.y[4]))<1.5 and np.max(abs(sol.y[5]))<3.1
    return sol.y[:,-1]


def square_and_pulses():
    assert (ALPHA+BETA-pi)/2 < .05
    worst=0.
    samples=np.linspace(-.4,.4,21)
    for p in samples:
        for q in samples:
            a,b=desired_pair(p,q)
            worst=max(worst,abs(source(a,b)-p),abs(source(a+ALPHA,b+BETA)-q))
    assert worst<2.e-14
    discrepancy=0.
    for old,current in ((.35,0.),(-.35,0.),(.4,.4),(-.4,.4),(.4,-.4),(-.4,-.4)):
        a,b=desired_pair(old,current)
        for eps in (0.,1.e-5):
            m,c=.9,-2.
            analytical=as_vector(*step(a,b,m,c,eps))
            numerical=integrate(a,b,m,c,eps)
            discrepancy=max(discrepancy,max(abs(numerical-analytical)))
            assert abs(numerical[4]-old)<.021
            assert abs(numerical[5]-(current-old))<.042
        if not current:
            # Hold initial memory fixed while varying just one target.
            _,_,m0,c0=step(a,b,0.,0.,0.)
            print('E: exact target (%+.2f,0), initial M=C=0, final M=%+.9f C=%+.9f'
                  %(old,m0,c0))
    assert discrepancy<1.e-10
    print('E: square 21x21 max residual %.3g; 12 pulse checks max error %.3g'
          %(worst,discrepancy))


def one_history(eps0):
    # U_0=V_0=(1,0), M_0=C_0=0.  Use a closed formula for cumulative
    # signal angles to avoid repeated small-angle roundoff.
    rho=exp(-TAU)
    m=c=0.
    maxM=maxC=sum_step=0.
    found={}
    for n in range(46000):
        offset=eps0*WEIGHTS[1]*(-expm1(-TAU*n))/(1-rho)
        a,b=ALPHA*(n+offset),BETA*(n+offset)
        old=source(a,b)
        u0,v0,m0,c0=step(a,b,m,c,0.)
        u,v,m,c=step(a,b,m,c,eps0*exp(-TAU*n))
        current=source(u,v)
        sum_step+=max(abs(m-m0),abs(c-c0),abs(u-u0),abs(v-v0))
        maxM=max(maxM,abs(m-old))
        maxC=max(maxC,abs(c-(current-old)))
        for sign in (1,-1):
            if sign not in found and abs(old-.35*sign)<.005 and abs(current)<.005:
                found[sign]=(n,old,current,m,c)
                assert abs(current)<.01 and m*sign>.3 and c*sign<-.28
    assert set(found)=={-1,1} and maxM<.021 and maxC<.042 and sum_step<.001
    if eps0==0.:
        assert (found[1][0],found[-1][0])==(1016,45863)
    for sign in (1,-1):
        print('E: eps=%.3g n=%d Xn=%+.9f Xnext=%+.9f Mnext=%+.9f Cnext=%+.9f'
              %((eps0,)+found[sign]))
    print('E: 46000 turns, eps=%.3g, max memory %.6g diff %.6g sum end defects %.6g'
          %(eps0,maxM,maxC,sum_step))


if __name__=='__main__':
    square_and_pulses()
    one_history(0.)
    one_history(1.e-5)
