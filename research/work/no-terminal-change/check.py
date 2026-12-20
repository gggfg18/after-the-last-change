"""Exact identity checks for the note. Run with Python 3 and SymPy 1.14.
These are algebra checks. No numerical simulation can prove the universal quantifiers.
"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent / 'deps'))
import sympy as S

n=0
def zero(expr):
    global n
    v=S.simplify(expr)
    if v != 0: raise ValueError((expr,v))
    n+=1
def report(description):
    print('%2d identities verified so far | %s' % (n,description))

kappa,rho,p,m,r,H,Lambda,Gamma=S.symbols('kappa rho p m r H Lambda Gamma',positive=True)
eta=S.diag(-1,1,1,1)
T=S.diag(rho,p,p,p)  # lower indices, fluid rest frame
tr=lambda a:S.trace(eta*a)
Ric=kappa*(T-tr(T)*eta/2)+Lambda*eta
R=tr(Ric)
S0=Ric-R*eta/4
zero(R-(4*Lambda+kappa*(rho-3*p)))
zero(tr(S0))
X2=S.Rational(4,3)*tr(S0*eta*S0)
zero(X2-kappa**2*(rho+p)**2)
X=kappa*(m+4*r/3)
zero(X2.subs({rho:m+r,p:r/3})-X**2)
dX=-3*H*m*S.diff(X,m)-4*H*r*S.diff(X,r)
zero(dX+kappa*H*(3*m+16*r/3))
zero(-dX-3*H*X-4*kappa*H*r/3)
zero(4*H*X+dX-kappa*H*m)
zero(S.exp(-3*Gamma*S.log(2)/(3*Gamma))-S.Rational(1,2))
zero(3*S.exp(-3*Gamma*S.log(6)/(3*Gamma))-S.Rational(1,2))
report('curvature scalar, dilution bounds, homogeneous and perturbed half times')

a,k=S.symbols('a k',real=True)
field=S.Matrix([a*H,k/a**2-kappa*(rho+p)/2,-3*H*(rho+p)])
constraint=H**2+k/a**2-(Lambda+kappa*rho)/3
zero((S.Matrix([constraint]).jacobian([a,H,rho])*field)[0])
theta=S.diag(1,-1,1)
for z in field.subs(H,-H)+theta*field: zero(z)
zero(constraint.subs(H,-H)-constraint)
static={a:1/S.sqrt(Lambda),k:1,H:0,rho:2*Lambda/kappa,p:0}
for z in [*field,constraint]:zero(z.subs(static))
report('Friedmann constraint, time reflection, exact Einstein-static solution')

b,h,G=S.symbols('b h G',real=True)
eps=3*(h**2+b**-2)-1
P=(2-eps)/3-2*h**2+2*G
zero(b**-2-(eps+P)/2+G)
zero(S.diff(eps,b)*h*b-S.diff(eps,h)*G+3*h*(eps+P))
u=S.symbols('u',positive=True)
B=S.exp(-u**4/4)
E=3*u**6+3*S.exp(u**4/2)-1
Q=1-S.exp(u**4/2)-3*u**6+6*u**2
# u=-s for incoming branch; u=s-d for an outgoing contraction.
for sigma in (1,-1):
    y=sigma*u**3
    du=-sigma
    der=lambda f: du*S.diff(f,u)
    with_sol={h:y,b:B,G:3*abs(sigma)**S.Rational(2,3)*u**2}
    zero(eps.subs(with_sol)-E)
    zero(P.subs(with_sol)-Q)
    zero(der(B)-y*B)
    zero(der(y)+3*u**2)
    zero(der(y)-B**-2+(E+Q)/2)
    zero(der(E)+3*y*(E+Q))
    for f,start,order in [(B,1,3),(y,0,2),(E,2,3),(Q,0,1)]:
        zero(f.subs(u,0)-start)
        for i in range(1,order+1): zero(S.diff(f,u,i).subs(u,0))
    # g in law B has the sign of h. Parametrize both half-lines by h=+/- u^3.
    zero(2*y*(-3*sigma*u**2)+6*u**5)
zero(E+Q-(6*u**2+2*S.exp(u**4/2)))
# Explicit sum of nonnegative terms on the stated domain 0<=u<=1/2.
zero(E-Q-S.Rational(1,2)-(6*u**6+4*(S.exp(u**4/2)-1)+6*(S.Rational(1,4)-u**2)))
zero(eps.subs({h:0,b:1})-2)
zero(P.subs({h:0,b:1,G:0}))
zero(S.integrate(1/(3*u**S.Rational(2,3)),(u,0,S.Rational(1,8)))-S.Rational(1,2))
report('both pressure laws, joining, conservation, non-restart, energy bounds, stopping time')
print('PASS | SymPy',S.__version__)
