"""Closed semiclassical equations. Symbolic identities and independent high-precision data."""
import sympy as s
import mpmath as mp
t=s.symbols('t',real=True);a=s.Function('a')(t);H=s.diff(a,t)/a
X=H**2+1/a**2;Y=s.diff(a,t,2)/a;R=6*(X+Y)
A,B,C=s.symbols('A B C')
trace=-12*A*X*Y-B*(s.diff(R,t,2)+3*H*s.diff(R,t))
rho=3*A*X**2+C/a**4+B*(H*s.diff(R,t)+X*R-R**2/12)
assert s.simplify(s.diff(rho,t)+H*(4*rho+trace))==0
assert s.simplify(12*(X**2+Y**2)-9*Y**2-3*(2*X+Y)**2+12*X*Y)==0
mp.mp.dps=125
pi=mp.pi;aq=1/(1440*pi**2);c=1/(4*pi**2)
def heat(b):
    return mp.fsum(n**3/mp.expm1(n*b) for n in range(1,151))/(2*pi**2)
b=mp.findroot(lambda y:2*heat(y)-c,(2,3))
assert abs(2*heat(b)-c)<mp.mpf('1e-107')
print('Thermal inverse parameter',mp.nstr(b,14))
for al in [aq,mp.mpf('.05'),mp.mpf('.75'),mp.mpf('.999')]:
    for r in [mp.mpf('1e-25'),mp.mpf('1e-6'),mp.mpf('.3'),1,100]:
        y=mp.mpf(1)+r
        def x(v):return (1-mp.sqrt((1-al)*(1-al/v**2)))/al
        def u(v):return -(v-1)*mp.sqrt(2/(1-al*(x(v)+1/v)/2))
        xx=x(y);h=u(y)/(2*y);yy=h*h+mp.diff(lambda w:u(w)/(2*w),y)*u(y)
        assert abs(h*h+1/y-xx)<mp.mpf('1e-100')
        assert abs(xx+(1-al*xx)*yy-1)<mp.mpf('1e-100')
print('Curvature, anomaly conservation and 20 contracting solutions passed')
D=mp.mpf('1.5')-3*aq-c
def data(l):
    k=l*l*(1-mp.exp(1-1/(11-l)) if l<11 else 1)
    b0=mp.exp(-mp.exp(-l**2))
    v=2*l*mp.exp(-l*l)*k
    def h(w):return 2*w**3*mp.exp(-w**2)*(1-mp.exp(1-1/(11-w)) if w<11 else 1)
    X=v*v+b0**(-2);Y=mp.diff(h,l)*k+v*v
    q=2*(1-X-Y)+4*aq*X*Y
    r=3*X-mp.mpf('1.5')-3*aq*X**2-c/b0**4
    p=r/3+q
    entropy=mp.log((r+3*q/4)*b0**4/D)-mp.exp(-2*l)
    return v,b0,q,r,p,entropy,k,X,Y
for l in map(mp.mpf,['10.001','10.05','10.5','10.99','11.1','12','14','15']):
    v,b0,q,r,p,S,k,x,y=data(l)
    assert 0<v and y<x and b0<1 and r>abs(p) and r+p>1
    energy=mp.diff(lambda u:data(u)[3],l)*k+3*v*(r+p)
    assert abs(energy)<mp.mpf('1e-115')
    ds=mp.diff(lambda u:data(u)[5],l)*k
    dz=-mp.exp(-l)*k
    assert ds>0
    assert abs(ds+dz*(2*mp.exp(-l)+mp.diff(lambda u:data(u)[2],l)*mp.exp(l)/(r+p)))<mp.mpf('1e-112')
    assert abs(1-y-x-q/2+2*aq*x*y)<mp.mpf('1e-111')
print('8 epochs including both sides of the cutoff. Smallest expansion rate tested',mp.nstr(v,7))
