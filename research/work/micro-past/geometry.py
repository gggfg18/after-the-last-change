"""High precision finite differences for E and G. See also the optional symbolic cross-check."""
from decimal import Decimal as Q,getcontext
getcontext().prec=210
pi=Q('3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628')
def diff(f,x):
    d=Q('1e-58')
    return (f(x+d)-f(x-d))/(2*d)
exp=Q.exp
log=Q.ln
sqrt=Q.sqrt
aq=1/(1440*pi**2);c=1/(4*pi**2)
def heat(b):
    return sum(n**3/(exp(n*b)-1) for n in range(1,65))/(2*pi**2)
b=Q('2.2482677256019')
assert abs(2*heat(b)-c)<Q('1e-13')
print('Thermal inverse parameter',b)
for al in [aq,Q('.05'),Q('.75'),Q('.999')]:
    for r in [Q('1e-25'),Q('1e-6'),Q('.3'),1,100]:
        y=Q(1)+r
        def x(v):return (1-sqrt((1-al)*(1-al/v**2)))/al
        def u(v):return -(v-1)*sqrt(2/(1-al*(x(v)+1/v)/2))
        xx=x(y);h=u(y)/(2*y);yy=h*h+diff(lambda w:u(w)/(2*w),y)*u(y)
        assert abs(h*h+1/y-xx)<Q('1e-96')
        assert abs(xx+(1-al*xx)*yy-1)<Q('1e-96')
print('20 contracting solutions passed')
D=Q('1.5')-3*aq-c
def data(l):
    k=l*l*(1-exp(1-1/(11-l)) if l<11 else 1)
    b0=exp(-exp(-l**2))
    v=2*l*exp(-l*l)*k
    def h(w):return 2*w**3*exp(-w**2)*(1-exp(1-1/(11-w)) if w<11 else 1)
    X=v*v+b0**(-2);Y=diff(h,l)*k+v*v
    q=2*(1-X-Y)+4*aq*X*Y
    r=3*X-Q('1.5')-3*aq*X**2-c/b0**4
    p=r/3+q
    entropy=log((r+3*q/4)*b0**4/D)-exp(-2*l)
    return v,b0,q,r,p,entropy,k,X,Y
for l in map(Q,['10.001','10.05','10.5','10.99','11.1','12','14','15']):
    v,b0,q,r,p,S,k,x,y=data(l)
    assert 0<v and y<x and b0<1 and r>abs(p) and r+p>1
    energy=diff(lambda u:data(u)[3],l)*k+3*v*(r+p)
    assert abs(energy)<Q('1e-109')
    ds=diff(lambda u:data(u)[5],l)*k
    dz=-exp(-l)*k
    assert ds>0
    assert abs(ds+dz*(2*exp(-l)+diff(lambda u:data(u)[2],l)*exp(l)/(r+p)))<Q('1e-109')
    assert abs(1-y-x-q/2+2*aq*x*y)<Q('1e-111')
print('8 epochs including both sides of the cutoff. Smallest expansion rate tested',format(v,'.6g'))
