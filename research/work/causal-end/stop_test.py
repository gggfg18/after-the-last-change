"""CF versus CE. Check CE67-78 by solving in proper time, independently of the parametric curves."""
import numpy as np, json, math
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
from pathlib import Path
a=1e-3
def data(n,s):
    if s==0:return 1.,0.,0.
    f=math.exp(-4/s)
    return 1+s**n*f, (n*s**(n-1)+4*s**(n-2))*f,(n*(n-1)*s**(n-2)+8*(n-1)*s**(n-3)+16*s**(n-4))*f
def response(n,h):
    # Solve |H|/alpha=R' for the constitutive function. Scaled g/alpha^2.
    if h<=0 or n==1 and h>=1:return 0.
    hi=1.
    while data(n,hi)[1]<h:hi*=2.
    s=brentq(lambda s:data(n,s)[1]-h,0,hi,xtol=2.e-15)
    r,v,b=data(n,s)
    return r*b
def length(n,u):
    return quad(lambda s:1/data(n,s)[0],0,u,epsabs=3e-13,epsrel=4e-13)[0]
Delta=length(6,np.inf)
assert abs(Delta-quad(lambda z:z**4/(z**6+math.exp(-4*z)),0,np.inf,epsabs=1e-12,epsrel=1e-12)[0])<1e-11
print('alpha times proper duration to collapse %.12f'%Delta)
for n in [1,6]:
    for s in np.geomspace(.025,200.,120):
        r,v,b=data(n,s)
        g=a*a*r*b
        H=a*v if n==1 else -a*v
        ep=3*H*H
        P=-ep+2*g
        rho=ep+3*r*r
        pt=P-r*r
        assert rho>=abs(pt) and b/r<=86
        assert abs(3*(H*H+r*r)-rho)<1e-14*rho
        assert abs(-g-r*r+(rho+pt)/2)<1e-13*rho
        assert abs(-6*H*g+3*H*(ep+P))<1e-12*max(1,abs(6*H*g))
        assert abs(response(n,v)/(r*b)-1)<1e-9
    # Integrate outwards in |alpha*t|, avoiding the non-unique endpoint at zero.
    def rhs(t,y):return [y[0]*y[1],response(n,y[1])]
    lo=.55
    r0,v0,_=data(n,lo)
    samples=np.linspace(lo,4. if n==1 else 2.2,51)
    times=[length(n,s) for s in samples]
    out=solve_ivp(rhs,[times[0],times[-1]],[r0,v0],t_eval=times,atol=1.e-13,rtol=5e-13,method='DOP853')
    assert out.success
    ref=np.array([data(n,s)[:2] for s in samples]).T
    np.testing.assert_allclose(out.y,ref,rtol=3e-9,atol=1e-10)
    # Separate-variables integral over log |H/alpha|, near the stationary state.
    l,r=map(lambda s: math.log(data(n,s)[1]),[.035,1.])
    check=quad(lambda u:math.exp(u)/response(n,math.exp(u)),l,r,epsabs=1e-11,epsrel=1e-11)[0]
    assert abs(check-length(n,1.)+length(n,.035))<1e-10
    print('n=%d forward/backward IVP, constraint, dominant energy, conservation and reciprocal integral passed'%n)
for z in [1e-2,1e-4,1e-6]:
    g=response(6,z)
    for length_in_logs in [1.,7.,30.]:
        v=quad(lambda u:math.exp(u)/(g*math.exp(u)/z),math.log(z)-length_in_logs,math.log(z))[0]
        assert abs(v-length_in_logs*z/g)<1e-12
    print('scaled cutoff %g, linear response time per log step %.10f'%(z,z/g))
# Store plot samples from independent quadratures. Last plotted limit is not a regular event.
plot={'duration':round(Delta,10)}
for n in (1,6):
    grid=np.linspace(0,6 if n==1 else 4,331)
    if n==6:grid=np.r_[grid,np.geomspace(4.1,40,36)]
    vals=[[round(length(n,s),11),round(1/data(n,s)[0],11)] for s in grid]
    plot['past' if n==1 else 'restart']=vals
Path(__file__).with_name('curves.json').write_text(json.dumps(plot,separators=(',',':')),'utf8')
