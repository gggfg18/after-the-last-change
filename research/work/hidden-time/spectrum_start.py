"""Finite checks of E1-E8. No simulation of Einstein evolution or claims of
uniqueness from samples. Direct strong collision integral and scalar identities.
"""
from math import exp, expm1, isclose, log, pi, sqrt
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import roots_laguerre, roots_legendre

LAM, KSTAR, MSTAR = 1/(96*pi), 7/8, 63/64
l, lw = roots_laguerre(64)
c, cw = roots_legendre(12)
cw = cw/2


def near(x, y, tol=3.e-12):
    assert isclose(float(x), float(y), rel_tol=tol, abs_tol=tol), (x, y)


def factors(k, r):
    return (4*k-3)/k**4 + (1-k)*r/k**5


def moments(k, b, speed):
    # Direct integration in the medium frame, with boosted argument of f.
    # Angular integral uses the direction of the medium-frame momentum.
    gamma = 1/sqrt(1-speed*speed)
    scale = k/(b*gamma*(1+speed*c))
    energy = scale[:, None]*l[None, :]
    pm = (4*pi*LAM)*(cw*scale)[:,None]*lw[None,:]*factors(k,k*l)[None,:]
    return np.array([np.sum(pm*energy**(j+2)) for j in range(3)])


def normalized(m):
    return 3*m[0]*m[2]/(4*m[1]**2)


def collision(k, r):
    # Integrate the gain-loss term in E6 at a fixed incoming r in the gas
    # frame, unit cross section. Divide out lambda exp(-r/K) on both sides.
    y = (k*l)[:,None,None]
    a = r+y
    radius = np.sqrt(r*r+y*y+2*r*y*c[None,:,None])
    z = (a+radius*c[None,None,:])/2
    weight = lw[:,None,None]*(cw*(1-c))[None,:,None]*cw[None,None,:]
    delta = factors(k,z)*factors(k,a-z)-factors(k,r)*factors(k,y)
    gain_loss = 4*pi*LAM*k*np.sum(weight*y*y*delta)
    derivative = (4/k**4-4*(4*k-3)/k**5-r/k**5-5*r*(1-k)/k**6
                  +r*factors(k,r)/k**2)
    near(gain_loss, (1-k)*derivative/72)
    return gain_loss, derivative


def sigma(x, p):
    if x <= 0:
        return 0.
    if x >= 1:
        return 36. if p == 1 else 0.
    return 36*x*(-log(x))**p/(1-x)


def wait(t, delay, p):
    if t <= delay or p == 1:
        return 0.
    return exp(-((p-1)*(t-delay))**(-1/(p-1)))


def test_moments():
    count = 0
    for k in (KSTAR, .9, .962, .999, 1.):
        assert np.min(factors(k,k*l))>0
        for b in (.83,1.,1.16):
            m = moments(k,b,0.)
            near(m[0], b**(-3)/12)
            near(m[1], b**(-4)/4)
            near(normalized(m), 1-(1-k)**2)
            for v in (-.25, -.01, .03, .2):
                mv = moments(k,b,v)
                gamma = 1/sqrt(1-v*v)
                near(mv[0],m[0]*gamma)
                near(mv[1],m[1]*gamma**2*(1+v*v/3))
                near(mv[2],m[2]*gamma**3*(1+v*v))
                near(normalized(mv),normalized(m)*(1+v*v)/(1+v*v/3)**2)
                count += 1
    near(normalized(moments(KSTAR,1.,0.)),MSTAR)
    # At the same physical initial spectrum the collision operator does
    # not vanish on its own. The zero cross section is essential.
    assert abs(collision(KSTAR,.5)[0])>1.e-4
    print('E1-E2: 15 spectra and %d boosted 3-moment checks'%count)


def entropy_deficit(k):
    # Relative entropy per particle with fixed number and mean energy.
    r = l*k
    mass = lw*r**2*k*factors(k,r)/2
    return np.dot(mass,np.log(factors(k,r))-(1-k)*l)


def test_wait():
    num = 0
    for p in (1.,1.125,1.25,1.5,1.9,2.):
        assert sigma(-.5,p)==sigma(0.,p)==0.
        assert sigma(1.,p)==sigma(1.1,p)==(36. if p==1 else 0.)
        for ell in (1.e-8,.001,.3,1.,8.,64.,320.):
            rounded = -log(exp(-ell))
            near(sigma(exp(-ell),p),36*rounded**p/expm1(rounded),5.e-11)
        for delay in (0., 3.5, 81.):
            assert all(wait(t,delay,p)==0. for t in (-2.,0.,delay))
            if p==1:
                assert wait(delay+10.,delay,p)==0.
                continue
            last = entropy_deficit(KSTAR)
            for ell in (5.,2.,.7,.2):
                # L=ln(1/x), dt=-dL/L**p, including the lower endpoint x=0.
                duration = quad(lambda u: u**(-p),ell,np.inf,epsabs=1.e-11,
                                epsrel=1.e-11,limit=150)[0]
                t = delay+duration
                x = wait(t,delay,p)
                near(x,exp(-ell),4.e-11)
                k = 1-sqrt(1-x)/8
                deficit = entropy_deficit(k)
                assert 0<deficit<last
                last = deficit
                mx = (normalized(moments(k,1.,0.))-MSTAR)/(1-MSTAR)
                near(mx,x)
                sig = sigma(x,p)
                dx = sig*(1-x)/36
                near(dx,x*(-log(x))**p)
                h = 1.e-4
                xp = (wait(t-2*h,delay,p)-8*wait(t-h,delay,p)
                      +8*wait(t+h,delay,p)-wait(t+2*h,delay,p))/(12*h)
                near(xp,dx,1.e-9)
                dk = dx/(16*sqrt(1-x))
                near(dk,sig*(1-k)/72)
                for r in (.1, 1., 3.5, 13., 30.):
                    rhs,df = collision(k,r)
                    near(sig*rhs,dk*df,2.e-11)
                    num += 1
    # Compare the finite-time endpoint integral on x directly away from zero.
    for p in (1.,1.25,1.5,2.):
        val = quad(lambda v:36/(1-v)/sigma(v,p),exp(-5),exp(-.2),
                   epsabs=1.e-12,epsrel=1.e-12)[0]
        near(val,quad(lambda z:z**(-p),.2,5.)[0])
    print('E3-E4: 15 delayed branches, 60 post-launch entropy and rate samples, %d strong collision equations'%num)


def test_estimates():
    # E5: direct norm in spherical coordinates for an anisotropic perturbation.
    radial = l/2
    weight = 4*pi*lw*radial**2/2
    # h=a*(1+cos(theta)/2)*f_*. The two exponential factors cancel
    # the Laguerre weight. Only the three isotropic moments enter x.
    h_unit = LAM*sqrt(np.dot(weight,(1+radial)**10*factors(KSTAR,radial)**2)
                      *np.dot(cw,(1+c/2)**2))
    for j in range(3):
        bound = sqrt(4*pi*quad(lambda r:r**(2*j+2)/(1+r)**10,0,np.inf)[0])
        assert moments(KSTAR,1.,0.)[j] < h_unit*bound
    # E6: a tilted cut divides velocities by 1-alpha*omega_1.
    for alpha in (0,.25,.8,.99):
        for u in np.linspace(-1,1,41):
            assert 1-alpha<=1-alpha*u<=1+alpha
            for eps in (.01,.001,.0001):
                ratio = eps**3*(1+eps)**10*exp(-2*eps)/(1-alpha*u)
                assert ratio<=2*eps**3/(1-alpha)
    # E7: logarithmic response on the positive side and the Jensen bound.
    y = np.logspace(-24,-6,80)
    values = np.array([sqrt(t)*sigma(sqrt(t),1.) for t in y])
    assert np.all(values<=19*y*np.log(1/y))
    assert np.mean(values)<=19*np.mean(y)*log(1/np.mean(y))
    print('E5-E7: weighted Cauchy bounds, 4 cut tilts and 80 log responses')


def test_sensitivity():
    # Use log L0 rather than storing very small seeds as floating point zeros.
    # For p=1 the Osgood time needed to reach x=e^-1 equals log L0.
    t = 3.
    for p in (1.,1.25,1.5,2.):
        limit = wait(t,0.,p)
        last = 2.
        for a in (1.,2.,4.,8.,16.,32.,64.,128.):
            if p==1:
                evolved = exp(-exp(a-t))
            else:
                duration = exp((1-p)*a)/(p-1)
                evolved = exp(-(exp((1-p)*a)+(p-1)*t)**(-1/(p-1)))
                near(evolved,wait(t+duration,0.,p))
            # Recover the evolved state by a separate integral in log L.
            # The direct x-integral can underflow for the smallest seeds.
            def clock(z):
                return quad(lambda u: exp((1-p)*u),z,a,epsabs=5.e-13)[0]-t
            z = brentq(clock,-4.,a,xtol=1.e-14)
            near(evolved,exp(-exp(z)))
            assert limit-1.e-14<=evolved<=last
            last=evolved
        near(last,limit)
        for cutoff in (.01,.0001,1.e-8):
            # Linear extension from 0 to cutoff. With exact zero input,
            # this regularization fixes the initial state; the time to move
            # from cutoff*e^-L to cutoff increases without bound as L grows.
            slope = sigma(cutoff,p)/cutoff
            assert slope>0 and slope*0==0
            for L in (1.,10.,100.):
                duration = quad(lambda u:36/(slope*(1-cutoff*exp(-u))),0,L)[0]
                assert duration>=36*L/slope*(1-1.e-13)
    print('E8: 32 logarithmic initial seeds, t=3, p=1 limit 0, p=2 limit %.9f'%wait(t,0.,2.))


if __name__=='__main__':
    test_moments()
    test_wait()
    test_estimates()
    test_sensitivity()
