"""Two independent integrations in each FLRW branch, with and without a calibrated clock."""
from math import atan,sqrt,asinh,exp,pi,log
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import brentq
D=quad(lambda a:1/sqrt(1+a**4),0,1,epsabs=2e-14)[0]
Dplus=quad(lambda a:1/sqrt(1+a**4),1,np.inf)[0]
chi=quad(lambda a:a*a/(1+a**4)**1.5,0,1)[0]
assert abs(D-Dplus)<2e-13 and abs(chi-quad(lambda a:a*a/(1+a**4)**1.5,1,np.inf)[0])<1e-13
print('F1-F3: conformal span, contraction proper duration, phase, no signals:',D,asinh(1)/2,chi,exp(-chi))
def model(a):
    r=a**-4;return r**.75/(1+r)
def branch(sign):
    def rhs(t,u):
        a=u[0];return [sign*sqrt(1+a**4),a,a*model(a)]
    return solve_ivp(rhs,[0,D*.994],[1,0,0],dense_output=True,rtol=3e-13,atol=1e-15,method='DOP853').sol
ap=branch(1);am=branch(-1)
eta=D*np.arange(1,994)/1000
A,T,C=ap(eta);b,t,c=am(eta)
assert np.max(abs(A*b-1))<1e-10 and np.max(abs(C-c))<1e-11
assert np.max(abs(T-(np.arcsinh(A*A)-asinh(1))/2))<2e-11
assert np.max(abs(t-(asinh(1)-np.arcsinh(b*b))/2))<2e-11
assert np.all((T>eta)&(eta>t))
for sign,traj in [(1,ap),(-1,am)]:
    for i in range(1,20):
        x=traj(D*i/20)
        exact=np.sqrt(np.sinh(asinh(1)+2*sign*x[1]))
        assert abs(x[0]-exact)<1e-10
assert np.allclose(A*model(A),b*model(b),rtol=1e-10,atol=1e-13)
print('993 per-branch time samples; same reference phases, different proper times.')
for val in [.2,.5,.8,.95,.99]:
    u=D*val
    a,t0,phase=ap(u);b,t1,ph=am(u)
    print(f'{val:.2f} eta={u:.6f} a+={a:.6f} a-={b:.6f} tau+={t0:.6f} tau-={t1:.6f} common phase={phase:.6f}')
