"""Check finite window extrema via direct integration. Numerical illustrations, not interval enclosures."""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq,minimize_scalar
from functools import lru_cache
from math import sqrt,log,tanh
@lru_cache(None)
def curve(k,mu):
    def rhs(t,u):
        b,y,z=u
        return [k*sqrt(1+b**4),z,-mu*b**2*y]
    return solve_ivp(rhs,[0,.03001],[1,0,1],method="DOP853",rtol=5e-14,atol=1e-17,max_step=.001,dense_output=True).sol
def val(t,k,p,s):
    return -s*np.log(curve(k,s*p)(t)[1]/t)
print('d, sign, matched coefficient, extremum/d, critical tolerance for sign, scaled tolerance')
for d in [.03,.02,.01,.005]:
    for s in [1,-1]:
        m=brentq(lambda p:val(d,-1,p,s)-val(d,1,.5,s),.5,2)
        def diff(t):return val(t,-1,m,s)-val(t,1,.5,s)
        assert abs(diff(d))<3e-14
        ans=minimize_scalar(lambda x:-diff(x*d),bounds=(.001,.999),method='bounded',options={'xatol':1e-7})
        V=-ans.fun
        assert .65<ans.x<.68 and V>0
        print(d,s,m,ans.x,tanh(V/4),tanh(V/4)/d**3)
        assert abs(tanh(V/4)/d**3/(sqrt(2)/162)-1)<2*d
        ps=np.unique(np.r_[np.linspace(.5,2,13),m])
        v={k:np.array([[0.,val(d*ans.x,k,p,s),val(d,k,p,s)] for p in ps]) for k in [-1,1]}
        ranges=np.ptp(v[-1][:,None,:]-v[1][None,:,:],axis=-1)
        assert abs(ranges.min()-V)<1e-13
print('I1-I3 numerical checks passed')
