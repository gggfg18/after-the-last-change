"""Checks of O1–O6. All frequencies refer to the bottom of the spectrum."""
import numpy as np
from scipy.integrate import quad
from math import pi, atan, sin, cos, log, exp
for a,c,m in [(.25,-.4,.6),(1,0,1),(2.3,4,.125)]:
    density=lambda t:m*a/pi/(a*a+(t-c)**2)
    tail=lambda t:m*(.5-atan((t-c)/a)/pi)
    for t in [-3,0,5]:
        assert abs(quad(density,t,np.inf)[0]-tail(t))<1e-10
    for y in [.1,.75,2]:
        for s in [-.2,3]:
            z=quad(lambda u: log(density(s+y*np.tan(u)))/pi,-pi/2,pi/2,epsabs=2e-10,epsrel=2e-10)[0]
            assert abs(exp(z)-m*a/pi/((s-c)**2+(a+y)**2))<1e-9
    E=quad(lambda w:2*m*a*w*exp(-2*a*w),0,np.inf)[0]
    assert abs(E-m/(2*a))<1e-10
    # Transform the two variables by t=c+a tan v in O5 and use midpoint sums.
    for n in (180,540,1620):
        u=(np.arange(n)+.5)*pi/n-pi/2
        f=m/(pi*a)*np.cos(u)**2
        gap=u[:,None]-u
        np.fill_diagonal(gap,1.)
        terms=(f[:,None]-f)*(np.log(f[:,None])-np.log(f))/np.sin(gap)**2
        np.fill_diagonal(terms,4*m/(pi*a)*np.sin(u)**2)
        val=terms.mean()*pi/4
    print("O5",a,c,m,E,val)
    assert abs(val/E-1)<.001
    q=.3*density(c+1)
    # Add q on (c-1,c), subtract it on (c,c+1). Perturbation is invisible outside.
    assert abs(quad(lambda u:q if u<c else -q,c-1,c+1,points=[c])[0])<1e-15
    for i in range(3,10):
        e=2.**(-i)
        # contribution of (e,1)^2 in positive distances from the step
        exact=log((1+e)**2/(4*e))
        assert abs(exact-quad(lambda u:1/(u+e)-1/(u+1),e,1)[0])<1e-10
# diagonal states for O2
mass=np.array([.22,.5,.28])  # never, finite, unbounded
for t in [0,1,10,1000000]:
    for p in [.15,.5,.95]:
        s=np.clip(p-np.r_[0,np.cumsum(mass)[:-1]],0,mass)
        err=s@np.array([0.,.5-atan(t)/pi,1.])/p
        assert (err==0)==(p<=mass[0])
        assert err>=max(0,p-.72)/p-1e-13
print("O2 and O6 checks passed")
