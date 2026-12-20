"""Independent finite checks of D2, D8-D10. They do not prove a uniform bound."""
import numpy as np
from scipy.special import roots_legendre, expn, j0, j1, jv

def rule(a,b,n):
    x,w=roots_legendre(n)
    return (b+a)/2+x*(b-a)/2,w*(b-a)/2

def bump(s):
    v=np.clip(1-np.asarray(s)**2,1e-13,None)
    return np.exp(-1/v)

s,w=rule(-1,1,130)
C=1/(2*np.pi*(w@(s*s*bump(s))))
V=C*s*bump(s)
def antiderivative(s):
    r=np.maximum(1-np.asarray(s)**2,1e-13)
    return -0.5*C*r*expn(2,1/r)
S=antiderivative(s)
assert abs(w@S+1/(2*np.pi))<1e-11
E=np.pi*(w@(V**2))
assert abs(E-4*np.pi*(w@((V/2)**2)))<1e-13
conv=0.
for u in (.01,.4,.76):
    h=1.e-5
    der=(antiderivative(u+h)-antiderivative(u-h))/(2*h)
    assert abs(der-C*u*bump(u))<1e-8
t=np.geomspace(10,1.e5,121)
r=t-.4+1/t
signal=-antiderivative(t-r)/(2*r)
assert np.all(signal>0) and np.all(np.diff(signal)<0)
print('Massless shell: energy',E,'signal ratio',signal[-1]/signal[0])

def B(y):
    z=np.sqrt(y)
    return j1(z)/z,-jv(2,z)/(2*y)

def interior(m,t,y):
    # Radial coordinate r=t-l*y. Use factored z^2 to preserve accuracy near the cone.
    a=m*m*t
    l=t/(1+(m*t)**2)
    ys=l*np.asarray(y)[:,None]+s
    x=1-ys/t
    z2=a*ys*(1+x)
    assert np.all(z2>0)
    b,db=B(z2)
    q=.5*a*((x*b)@(w*S))
    u=-.5*a*(b@(w*S))
    dq=.5*a*((b/t-2*a*x*x*db)@(w*S))
    du=a*a*((x*db)@(w*S))
    return q,u,dq,du

def kernel(m,t,r):
    z=m*np.sqrt((t-r+s)*(t+r-s))
    return .5*((w*V)@j0(z))
for m,t in [(.07,6.),(.3,8.),(1.9,13.),(.01,1.e3)]:
    l=t/(1+(m*t)**2)
    for r in (1.,t/2,t-2.1):
        q,u,dq,du=[k[0] for k in interior(m,t,[(t-r)/l])]
        h=1.e-4
        a=(kernel(m,t+h,r)-kernel(m,t-h,r))/(2*h)
        b=(kernel(m,t,r+h)-kernel(m,t,r-h))/(2*h)
        conv=max(conv,abs(q-kernel(m,t,r)),abs(du-a),abs(dq-b))
assert conv<1e-8
print('Radial convolution and first derivative residual',conv)

# Test D10 in disjoint radial layers. Vacuum variance bounded via Parseval and Cauchy.
y,wy=rule(.04,.16,128)
yy=(y-.1)/.06
zeta=.2*bump(yy)
chi=2*yy*zeta/(.06*(1-yy**2)**2)
assert abs(wy@chi)<1.e-10
var=4*np.pi*np.sqrt((wy@zeta**2)*(wy@chi**2))
def comparison(m,t):
    a=m*m*t
    l=t/(1+(m*t)**2)
    assert l*.04>2
    q,u,dq,du=interior(m,t,y)
    mu=4*np.pi*((wy*chi)@q)
    mu2=4*np.pi*((wy*zeta)@(-l*dq))
    assert abs(mu-mu2)<a*1.e-10
    low=.5*np.exp(-var/2)*abs(np.sin(mu))
    # D9 interpolation on the odd/even H^1 extensions, including the exponential tail.
    end=t/l
    cells=[2/l]
    while cells[-1]<end:
        cells.append(min(end,2*cells[-1]+.25))
    Y,W=map(np.concatenate,zip(*(rule(v,b,80) for v,b in zip(cells,cells[1:]))))
    q,u,dq,du=interior(m,t,Y)
    q0,u0,_,_=[k[0] for k in interior(m,t,[2/l])]
    def norm(arr,tail,derivative=False):
        return np.sqrt(2*l*(W@arr**2)+tail*tail*(1/l if derivative else l))
    nq,nu=norm(q,q0),norm(u,u0)
    dg,dug=norm(dq,q0,True),norm(du,u0,True)
    top=np.sqrt(np.pi*(nq*(dg+m*nq)+nu*(dug+m*nu)))
    assert 0<low<top<2*a and low>a*1.e-6
    return low/a,top/a
for m in (1/1024,1/4096,1/16384,1/65536):
    bounds=[comparison(m,t) for t in (256.,1/m,.005/m**2)]
    print('m',m,'D10 lower and D9 upper divided by m^2 t, regimes mt small, 1, large',bounds)
