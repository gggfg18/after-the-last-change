"""Reproduce identity checks with SymPy 1.14 and mpmath 1.3.
Run python verify.py. The finite tests do not replace the proofs in the note.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'no-terminal-change'/'deps'))
import sympy as S
from mpmath import mp
rational=S.Rational
count=0
def exact(expr):
    global count
    v=S.simplify(expr)
    if v!=0: raise ValueError(expr,v)
    count+=1
def done(s):print(f"{count:2} identities, cumulative | {s}")

L=S.symbols("L",positive=True)
F=S.exp(-L**2)
D=lambda x:L**2*S.diff(x,L)
z=S.exp(-L)
b=S.exp(-F)
h=2*L**3*F
dh=(6*L**4-4*L**6)*F
rho=3*(h**2+b**(-2))-rational(3,2)
Q=2*(1-S.exp(2*F))-4*h**2-2*dh
P=rho/3+Q
exact(D(z)+z*L**2)
exact(D(b)-b*h)
exact(D(h)-dh)
exact(dh-b**(-2)+(rho+P)/2)
exact(D(rho)+3*h*(rho+P))
exact(Q-2*(1-S.exp(2*F))+16*L**6*F**2-(8*L**6-12*L**4)*F)
exact(3*h**2+3*b**(-2)-rational(3,2)-rho)
exact(rho+P-2*(b**(-2)-dh))
exact(S.diff(Q,L)-(8*L*S.exp(2*F)*F+(64*L**7-96*L**5)*F**2+(-16*L**7+72*L**5-48*L**3)*F))
n=1/b**3
exact(D(n)+3*h*n)
done("finite stopping solution and independent conservation identities")
# Holding the number, entropy and reaction coordinate as separate variables.
N,sigma,Z,theta,f=S.symbols("N sigma Z theta f",real=True,positive=True)
q=S.Function("q")(Z)
R=rational(3,2)*N**rational(4,3)*S.exp(sigma+Z**2)-rational(3,4)*q
p=N*S.diff(R,N)-R
W=R+p
G=S.diff(q,Z)*f
dS=f*(2*Z-S.diff(q,Z)/W)
def flow(t):
    return -N*theta*S.diff(t,N)+dS*S.diff(t,sigma)-f*S.diff(t,Z)
exact(p-R/3-q)
exact(S.diff(R,sigma)-3*W/4)
exact(S.diff(R,Z)-rational(3,4)*(2*W*Z-S.diff(q,Z)))
exact(flow(R)+W*theta)
exact(flow(p)+W*theta/3+G)
exact(flow(W)+4*W*theta/3+G)
exact(flow(sigma+Z**2)+G/W)
v=S.symbols("v",positive=True)
cv=S.hessian(v**(-rational(1,3))*S.exp(sigma+Z**2),(v,sigma,Z)).subs({v:1,sigma:0,Z:0})
for k,minor in enumerate([rational(4,9),rational(1,3),rational(2,3)],start=1):exact(cv[:k,:k].det()-minor)
done("Gibbs relation, pressure equation, sign of D eta, Hessian minors")
w,kx,ky,kz,c=S.symbols("omega k_x k_y k_z W",real=True)
mat=S.Matrix([[3*w/c,kx,ky,kz],[kx,c*w,0,0],[ky,0,c*w,0],[kz,0,0,c*w]])
exact(mat.det()-c**2*w**2*(3*w**2-kx**2-ky**2-kz**2))
M=S.Function('v')(L)
dm=lambda t:M*S.diff(t,L)
hm=2*L*M*F
hm1=2*M*((1-2*L**2)*M+L*S.diff(M,L))*F
qm=2*(1-S.exp(2*F))-4*hm**2-2*hm1
rm=3*(hm**2+b**(-2))-rational(3,2)
pm=rm/3+qm
exact(dm(b)-hm*b)
exact(dm(hm)-hm1)
exact(hm1-b**(-2)+(rm+pm)/2)
exact(dm(rm)+3*hm*(rm+pm))
exact(dm(dm(b*b))-2*(b*b-1)+b*b*qm)
y=S.symbols("y",positive=True)
exact(2*(y**(-3)-1)/3+1-y**(-2)-(y-1)**2*(y+2)/(3*y**3))
tau,delta=S.symbols("tau delta",positive=True)
x=1+delta*S.exp(S.sqrt(2)*tau)
hp=S.diff(x,tau)/(2*x)
rp=3/(2*x**2)
exact(S.diff(x,tau,2)-2*(x-1))
exact(hp**2+1/x-(rp+rational(3,2))/3)
exact(S.diff(hp,tau)-1/x+2*rp/3)
exact(S.diff(rp,tau)+4*hp*rp)
done("sound symbol, arbitrary rate v(L), homogeneous instability")
# Verify the AdS isometry and time orientation at the chosen point.
a,ell,chi,t=S.symbols("a ell chi t",real=True)
boost=S.Matrix([[1,0,0],[0,S.cosh(a),S.sinh(a)],[0,S.sinh(a),S.cosh(a)]])
metric=S.diag(-1,-1,1)
X=ell*S.Matrix([S.cos(t)/S.cos(chi),S.sin(t)/S.cos(chi),S.tan(chi)])
for e in boost.T*metric*boost-metric:exact(e)
jac=X.jacobian([t,chi])
for e in jac.T*metric*jac-ell**2/S.cos(chi)**2*S.diag(-1,1):exact(S.trigsimp(e))
tangent=(boost*X).diff(a).subs({a:0,t:2*S.pi})
exact((tangent.T*metric*tangent)[0]+ell**2*S.tan(chi)**2)
exact((tangent.T*metric*jac[:,0].subs(t,2*S.pi))[0]+ell**2*S.tan(chi)/S.cos(chi))
done("AdS boost, induced metric, tangent causal character")
# High precision sampling. The values of exp(-L^2) below can underflow IEEE-754.
mp.dps=250
def require(cond):
    if not cond:raise ArithmeticError("sampling check failed")
B=100*6**7*mp.exp(-24)
require(B<mp.mpf('0.0011'))
print("upper bound on |Q_z / z| for L >= 6:",mp.nstr(B,12))
def data(l):
    small=mp.exp(-l*l)
    h=2*l**3*small
    dh=(6*l**4-4*l**6)*small
    q=-2*mp.expm1(2*small)-4*h*h-2*dh
    rho=mp.mpf(3)/2+3*(h*h+mp.expm1(2*small))
    sigma=mp.log1p(mp.expm1(2*small)-dh)-4*small-mp.exp(-2*l)
    return h,dh,q,rho,sigma
print('L      z              h              d(sigma)/ds        residual')
for i in range(6,21):
    l=mp.mpf(i)
    h,dh,Qv,r,sig=data(l)
    p=r/3+Qv
    ds=l*l*mp.diff(lambda x:data(x)[4],l)
    dz=mp.exp(-l)
    qz=-mp.diff(lambda x:data(x)[2],l)/dz
    err=abs(ds-dz*l*l*(2*dz-qz/(r+p)))
    require(h>0 and dh<0 and ds>0 and r>abs(p) and abs(qz/dz)<B)
    require(err<mp.mpf("1e-200") and abs(mp.diff(lambda x:data(x)[0],l)*l*l-dh)<mp.mpf('1e-210'))
    if i in [6,8,10,12,16,20]:
        print(i,*[mp.nstr(u,7).rjust(14) for u in (dz,h,ds,err)])
print("PASS | SymPy",S.__version__,"| working precision",mp.dps,"digits")

