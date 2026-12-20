"""Closed FLRW checks in xi and proper t. The plot stops before either extreme."""
from pathlib import Path
import numpy as np, json
from scipy.integrate import solve_bvp,solve_ivp,quad
from scipy.optimize import brentq
from scipy.special import expit
def critical(eta,k,T=20):
    rf=brentq(lambda r:3*r*r-2-(1-eta)*r**3,.80,1)
    def G(x,r):return (3*r**2-2-(1-eta*expit(k*x))*r**3)/(3*r**5)
    def ode(x,y):return np.array([y[1],G(x,y[0])])
    def solve(x,r0,rend):
        sol=solve_bvp(ode,lambda u,v:[u[0]-1,v[0]-rend],x,np.array([r0,np.gradient(r0,x)]),tol=3e-11,max_nodes=60000)
        assert sol.success,sol.message
        return sol.sol
    x=np.linspace(-T,T,601)
    sol=solve(x,1-(1-rf)*expit(x),rf)
    u=np.linspace(-T,T,2001)
    r,rp=sol(u)
    assert r.max()<=1+1e-9 and r.min()>=rf-1e-9 and rp.max()<1e-9
    assert np.max(abs(sol(u,1)[1]-G(u,r)))<2e-9
    def past(delta):
        if not delta:return sol
        x=np.linspace(-T,0,271)
        return solve(x,sol(x)[0]+delta*np.exp(x),sol(0)[0]+delta)
    def initial(s):
        r,v=s(0)
        a=1/r
        R=3*a*a+3*v*v-a**4-2*(1-eta/2)*a
        Rspec=quad(lambda x:2*eta*k*expit(k*x)*expit(-k*x)/s(x)[0],-T,0,epsabs=1e-10)[0]
        assert abs(R-Rspec)<5e-8,(R,Rspec)
        return [a,-v*r,.5,R,0.]
    print('eta, kappa, r_final, a0, v0, z0, R0',eta,k,round(rf,9),np.round(initial(sol)[:4],9).tolist())
    return sol,past,initial,ode,rf
for e,k in [(.18,1),(.55,3.5),(1,2)]:
    sol,past,initial,ode,rf=critical(e,k)
    for delta in [.002,-.002]:
        q=past(delta)
        assert (q(0)[1]-sol(0)[1])*delta>0
# k=2, eta=1 only below
sol2,past2,initial2,_,_=critical(1,2,26)
assert np.max(abs(sol2(0)-sol(0)))<1e-8
def proper(t,y):
    a,v,z,R,x=y
    dz=2*z*(1-z)/a**3
    return [v,a/3-(1-z)/(3*a*a)-R/(3*a**3),dz,2*a*dz,a**-3]
def cutoff(t,y):return (y[0]-.25)*(3.3-y[0])
cutoff.terminal=True
def sample(delta):
    p=past(delta)
    y0=initial(p)
    def run(v):
        res=solve_ivp(proper,[0,v],y0,method='DOP853',atol=1e-12,rtol=2e-12,dense_output=True,max_step=.04,events=cutoff)
        assert res.success
        return res
    early,late=run(-3),run(8)
    t=np.r_[np.linspace(-3,0,121)[:-1],np.linspace(0,late.t[-1],321)]
    a,v,z,R,x=np.column_stack((early.sol(t[:120]),late.sol(t[120:])))
    residual=np.abs(v*v+1-a*a/3-2*(1-z)/(3*a)-R/(3*a*a))
    assert max(residual)<1e-8 and max(abs(z-expit(2*x)))<2e-9
    assert np.all(R>0) and np.all(np.diff(R)>-1e-10)
    assert max(abs(1/a[:120]-p(x[:120])[0]))<2e-8
    if delta==0:
        assert max(abs(1/a-sol(x)[0]))<2e-7
        assert v.min()>0 and 1.224<a[-1]<1.225
    elif delta>0:
        assert a[-1]<.26 and v[-1]<0
    else:
        assert a[-1]>3.29 and v[-1]>0
    print('delta t_cut a_cut z_cut',delta,*np.round([t[-1],a[-1],z[-1]],8))
    return np.round(np.column_stack((t,a,z)),8).tolist()
curves=[sample(d) for d in (.005,0,-.005)]
Path(__file__).with_name('curves.json').write_text(json.dumps(curves,separators=(',',':')),'utf8')
# Integrate to a FIXED distance from the reference at equal z.
def lag(delta):
    def rhs(x,q):
        r,v,t=q
        return [v,ode(x,q)[1],r**-3]
    def diff(x,q):return abs(q[0]-sol(x)[0])-.02
    diff.terminal=True
    u=solve_ivp(rhs,[0,14],[*past(delta)(0),0.],method='DOP853',events=diff,max_step=.03,rtol=1e-12,atol=1e-13)
    assert u.success and len(u.t_events[0])==1
    return u.y[2,-1]
for sign in [-1,1]:
    t=[lag(sign*10.**(-j)) for j in range(3,8)]
    slopes=np.diff(t)/np.log(10.)
    print('sign, times, slopes, predicted slope',sign,np.round(t,5).tolist(),np.round(slopes,5).tolist(),round(1/np.sqrt(2-rf**2),5))
    assert abs(slopes[-1]-1/np.sqrt(2-rf**2))<.008
