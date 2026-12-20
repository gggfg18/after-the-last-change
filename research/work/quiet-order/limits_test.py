"""Independent finite checks. Extreme-time comparisons are done on log scales."""
from math import exp, log, pi, sin, cos, acos, sqrt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
rng=np.random.default_rng(5542)

# Uniform separation of the chosen plateaux and scales at a blank.
for j in range(2,10001):
    assert 1/(4*j*j)+1/(4*(j+1)**2) < 1/j-1/(j+1)
# X_j is enormous. Verify coefficients and the logarithms of error ratios,
# not eps itself; no floating point zero is used as a positive mass.
for j in range(2,93):
    a=4+2*pi*j
    X=exp(a)
    assert -X+1.5*X/exp(1)+log(1+a)<-.40*X
    assert exp(2)>6 and exp(1)>2 and 3/exp(1)>1
    for k in (2,5,16,50):
        assert k*log(6*X)-3*X+1.5*X < -1.4*X
    assert exp(a+2) > 6*X
print("G/H: 9999 separated supports, 91 log-scale comparisons per bound")

# D4 and D5: stabilizer of labelled marks vs unlabelled set. A reflection
# in a direction perpendicular to the anchored span can move the date.
L=np.diag([-1.,1.,1.,1.,1.])
E=np.eye(5)
def norm(v):return float(v@L@v)
def date(v):
    return float(np.arctan2(1.,v[0]))
for k in (3,4,5):
    for j in range(80):
        x=rng.normal(size=(k,4))
        x/=np.linalg.norm(x,axis=1)[:,None]
        P=np.column_stack([np.ones(k),x])
        Q=P@L@P.T
        assert np.linalg.matrix_rank(Q)==k
        proj=P.T@np.linalg.solve(Q,P@L)
        ref=2*proj-E
        assert np.allclose(ref@P.T,P.T,atol=3.e-9)
        assert np.allclose(ref.T@L@ref,L,atol=4.e-8)
        if k<5:assert np.linalg.norm(ref[:,0]-E[0])>1.e-8
        else:assert np.max(abs(ref-E)) < 1.e-7
W=np.stack([(E[0]+E[1])/sqrt(2),(E[0]-E[1])/sqrt(2),sqrt(2)*(E[0]+E[2])])
assert np.allclose(W@L@W.T,E[:3,:3]-1)
vec=W[0]-W[2]
g=E-2*np.outer(vec,vec@L)/norm(vec)
assert np.allclose(g@W.T,W[[2,1,0]].T)
assert np.linalg.norm(g[:,0]-E[0])>.5
print("D: 240 fixed-span reflections, one unlabelled permutation")
for l in (4.,12.,22.):
    out=[date(np.array([np.cosh(l)*np.cos(t)+np.sinh(l)])/sin(t)) for t in (1.,2.)]
    assert 0<out[0]<out[1]<6*exp(-l)
print("D7: two dates under large boosts",f"{out[0]:.3g}",f"{out[1]:.3g}")

# E5: decreasing chain of dates and positions tends to a boundary point.
# Along a great circle the angular drift is strictly slower than light.
for _ in range(400):
    t=rng.uniform(.0001,4.)
    a=rng.uniform(-pi,pi)
    speed=rng.uniform(-.95,.95)
    values=[]
    for n in range(44):
        r=2**(-n)
        values.append(t-r>abs((a-r*speed+pi)%(2*pi)-pi))
    assert values==sorted(values)
    if abs(t-abs(a))>1.e-10:assert values[-1]==(t>abs(a))
print("E: 400 cut membership checks")

# H2/H3: eigenvalue checks of the exact quadratic form derivative
# in the homogeneous (N frozen) part for a wide, finite test interval.
# Normalize Z by sqrt(eps*N), so small positive terms are not rounded away.
h,Hmax=.23,1.4
c0=.01
worst=-1e9
for eps in np.geomspace(1.e-14,.1,17):
    for H in (h,.7,Hmax):
        for n in [1.,3.,100.,1.e4,1.e6]:
            B=sqrt(eps*n)
            A=np.array([[-3*H,-B],[B,0.]])
            Q=np.array([[1.,c0*eps/B],[c0*eps/B,1.]])
            D=A.T@Q+Q@A
            assert np.linalg.eigvalsh(Q).min()>.9
            worst=max(worst,np.linalg.eigvalsh(D/eps).max())
assert worst<-.009
print("G7/H3: 255 frozen quadratic inequalities, largest scaled eigenvalue %.6g"%worst)

# I2-3: stationary-angle radial force and negative-branch late regime.
# Once q lies inside the uncoupled region, evolve the full reduced gravity
# equations there; check conservation, radius and damping at finite dates.
for x in np.geomspace(.01,500.,300):
    for d in [0.,pi]:
        normalized=x*x*(1/(4*x*x)+2*sin(d/2)**2+1/(2*x**3))
        assert normalized>.25
for eps in [.05,.2,1.]:
    # Lambda=3; u=1/a. Free field momentum P>0, spatial markers zero.
    def energy(v):
        u,H,P,Q,V,m,w=v
        return .5*(P**2+V**2+w**2+eps*(Q**2+m**2))
    def rhs(s,v):
        u,H,P,Q,V,m,w=v
        return [-H*u,u**2-.5*(P**2+V**2+w**2),-3*H*P,V,
                -3*H*V-eps*Q,w,-3*H*w-eps*m]
    init=[.2,0.,.03,.23,0.,.12,.003]
    init[1]=sqrt(1+energy(init)/3-init[0]**2)
    t=np.linspace(0,160,270)
    sol=solve_ivp(rhs,(0.,160.),init,t_eval=t,method='DOP853',rtol=1e-11,atol=1e-13,max_step=.25)
    assert sol.success
    u,H,P,Q,V,m,w=sol.y
    err=np.max(abs(3*(H**2+u**2)-3-energy(sol.y)))
    assert err<1e-10 and np.max(abs(Q))<.25
    assert abs(Q[-1])<.02 and abs(m[-1])<.01
    assert np.max(np.diff(energy(sol.y)))<1.e-14
    print("I: late regime, eps %.3g, residual %.3g, final amplitude %.5g"%(eps,err,abs(Q[-1])))

# J5: a past material level gives a set of unlabelled congruent caps.
# Only the affine direction space is used, not the true angular radius.
maxerr=0.
for r in [1/12,.22,1.1,pi/2,2.95]:
    for _ in range(25):
        x=rng.normal(size=(24,4)); x/=np.linalg.norm(x,axis=1)[:,None]
        u=rng.normal(size=4); u/=np.linalg.norm(u)
        b=rng.uniform(-1.8,1.8)
        B=np.eye(5);B[0,0]=np.cosh(b); B[1:,0]=B[0,1:]=np.sinh(b)*u
        B[1:,1:]+=(np.cosh(b)-1)*np.outer(u,u)
        Y=np.column_stack([np.full(len(x),cos(r)),x])@B.T/sin(r)
        Y=Y[rng.permutation(len(Y))]
        _,d,z=np.linalg.svd((Y[1:]-Y[0])@L)
        assert d[-1]<1e-11<d[-2]
        axis=z[-1]*np.sign(z[-1,0])/sqrt(-norm(z[-1]))
        for t in [.01,.45,2.,3.1]:
            y=B@np.r_[cos(t),x[0]]/sin(t)
            maxerr=max(maxerr, abs(np.arctan2(1.,-axis@L@y)-t))
assert maxerr<1e-10
print("J: 125 past cap families, 500 hidden dates, max error %.3g"%maxerr)
