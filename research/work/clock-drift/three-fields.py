"""Equation and independent numerical checks for T and E. Float and Decimal tests illustrate proofs."""
from decimal import Decimal as D, getcontext
from itertools import permutations
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import root
from math import exp,log,sin,cos
# T2: trajectory with nonconstant friction and potential.
L=np.array([.3,1.5,3.1])
def rhs(t,Y):
    z,p=Y[:3],Y[3:]
    return np.r_[p,-(1+.2*sin(t))*p-(.3*cos(t)+L)*z]
f=solve_ivp(rhs,[0,1.1],[0.,0.,0.,1.,.44,2.3],method='DOP853',rtol=3e-14,atol=2e-16,dense_output=True).sol
def ratios(x,perm):
    # true proper time x+0.1x²
    t=x+.1*x*x;T=1+.2*x
    y=f(t);vel=rhs(t,y)
    z,v,acc=np.array([y[:3],y[3:]*T,vel[3:]*T*T+y[3:]*.2])[:,list(perm)]*np.array([.9,1.3,2.5])
    vals=z[:2]/z[2]
    dr=(v[:2]-vals*v[2])/z[2]
    ddr=(acc[:2]-vals*acc[2]-2*dr*v[2])/z[2]
    al,be=L[list(perm[:2])]-L[perm[2]]
    a=dr[0]*ddr[1]-dr[1]*ddr[0]
    b=al*vals[0]*dr[1]-be*vals[1]*dr[0]
    return (a/b)**.5
err=max(abs(ratios(x,p)-(1+.2*x)) for x in np.linspace(.15,.97,110) for p in permutations(range(3)))
assert err<1e-8,err
print('T2 6 ordered ratio choices, variable h,q and nonlinear parameter, error:',err)
# T3, T8
for h in [1e-3,.01,.13,.5,.55]:
    val=quad(lambda u:(2/(5*u*2*u-8*u*u))**.5,h,1)[0]
    assert abs(val+log(h))<1e-10
for t in [.01,.005,.0025]:
    vals=f(t)[:3]/[1,.44,2.3]
    z=vals[:2]/vals[2]-1
    assert abs(z[1]/z[0]-(L[1]-L[2])/(L[0]-L[2]))<t**2
for b in [.5,.75]:
    u=np.linspace(2,3,101);v=u*u+1
    du=-np.sqrt(((2-b)*u*u-b)/2);ddu=(2-b)*u/2
    H=-(ddu+u)/du
    assert max(abs(2*du**2+2*u*ddu+H*2*u*du+b*v))<1e-12
# T4: two solutions near a finite singularity
def crunch(s,nu,lam):
    c=1.;x=y=z=0
    for i in range(15):
        r=nu+2*i;term=c*s**r
        x+=term;y+=term*r/s;z+=term*r*(r-1)/s**2
        c*=-lam/((r+2)*(r+1.5))
    assert abs(z+y/(2*s)+lam*x)<1e-9
    return x,y
for s in np.linspace(.001,.12,200):
    u,v=crunch(s,0,7);y,g=crunch(s,.5,12)
    assert u>0 and y>0 and g*u-y*v>0
print('T3, T4, T8 passed')
# T6: change duration at fixed endpoint amplitudes, using three internal friction pulses
rates=np.array([1.,2.,3.]);masses=rates*(8-rates)
def basis(x):
    if x<=.1 or x>=.96:return np.zeros(3)
    return np.exp(-.04/(x-.1)-.04/(.96-x))*np.array([1,x,x*x])
def final(par,T=1.000005):
    def deriv(x,y):
        return np.r_[y[3:],-masses*y[:3]-(8+basis(x)@par)*y[3:]]
    return solve_ivp(deriv,[0,T],np.r_[np.ones(3),-rates],method='DOP853',atol=1.e-14,rtol=3e-13).y[:3,-1]*np.exp(rates)-1
jac=np.empty((3,3))
for i,r in enumerate(rates):
    for j in range(3):
        jac[i,j]=quad(lambda x:r*(1-exp(-(8-2*r)*(1-x)))/(8-2*r)*basis(x)[j],.1,.96,epsabs=2e-13)[0]
        v=np.eye(3)[j]*.0001
        assert abs((final(v,1.)-final(-v,1.))[i]/.0002-jac[i,j])<5e-8
assert abs(np.linalg.det(jac))>1e-10
solution=root(final,np.zeros(3),jac=lambda x:jac)
assert max(abs(final(solution.x)))<1e-10
print('T6 same endpoint for T=1, 1.000005, max discrepancy:',max(abs(final(solution.x))))
# E1-E3: integrate proper time power series at high precision without a graph expansion
getcontext().prec=86
def series(k,mu):
    n=22
    b=[D(1),-4*k*D(2).sqrt()]
    z=[D(0),D(1)]
    for j in range(n):
        b.append((16*b[j]+24*sum(b[i]*b[j-i] for i in range(j+1)))/((j+1)*(j+2)))
        qz=(mu-D('.25'))*z[j]+D('.75')*sum(b[i]*z[j-i] for i in range(j+1))
        z.append(-qz/((j+2)*(j+1)))
    return z[1:]
def ev(c,t):
    v=0
    for x in c[::-1]:v=t*v+x
    return v
n=0
for ks in [-1,1]:
    for case in [('-.8','.2','1.61'),('1.24','1.23','1.22'),('0','.5','-2')]:
        for mu in permutations(list(map(D,case))):
            co=[series(ks,m) for m in mu]
            p,q=mu[1]-mu[0],mu[2]-mu[0]
            for pts in [[1,2,3,4,7],[1,2,4,20,41],[10,11,12,13,14]]:
                data=[]
                for i,g in enumerate(pts):
                    t=D(g)*D('1e-5')
                    common=D('1.8') if i%2 else D('.6')
                    amp=[common*ev(c,t)*D(u) for c,u in zip(co,['.7','3','2.1'])]
                    x=(amp[1]/amp[0]).ln();y=(amp[2]/amp[0]).ln()
                    data.append([x,y])
                    U=-6*(ev(co[1],t)/ev(co[0],t)).ln()/p
                    V=-6*(ev(co[2],t)/ev(co[0],t)).ln()/q
                    C=(20*mu[2]-mu[1]-mu[0]+9)/9450
                    est=((V-U)/(q-p)-U**2/30-C*U**3)/U**D('3.5')*1050
                    assert abs(est+3*ks*D(2).sqrt())<100*t
                X,Y=map(list,zip(*data))
                for r in range(1,5):
                    Y=[(Y[j+1]-Y[j])/(X[j+r]-X[j]) for j in range(len(Y)-1)]
                    if r==2:sg=Y[0]
                assert ks*sg*Y[0]<0
                n+=1
print('E1-E3 divided difference signs, raw data with arbitrary common gains:',n)
# T9-T10: growing friction. Integrate logarithmic derivatives and log fields;
# the theorem controls the whole future beyond these diagnostic segments.
for W in [100.,1000.]:
    for kind in ('infinite','finite'):
        def g(t,X):
            Dm=W*exp(t) if kind=='infinite' else W/(1-t)
            return np.r_[masses-Dm*X[:3]+X[:3]**2,-X[:3]]
        stop=4 if kind=='infinite' else .995
        sol=solve_ivp(g,[0,stop],np.zeros(6),method='Radau',rtol=2e-10,atol=1.e-13,dense_output=True)
        assert sol.success
        z=sol.sol(np.linspace(0,stop,301)[1:])
        assert np.min(np.diff(z[:3],axis=0))>0
        assert np.min(np.exp(z[3:]))>1-15/W
        print('T9-T10',W,kind,'minimum sampled amplitude',np.min(np.exp(z[3:])))
