"""Checks for G. Solve only the smooth initial-value problems.
The lower-solution inequalities and the final quadratures are independent
checks; no numerical solver is asked to select a branch at singular data.
"""
from math import exp, log, sin, cos, pi, sqrt
import numpy as np
from scipy.integrate import solve_ivp, quad

A=1/sqrt(6)
def close(a,b,tol):
    assert abs(a-b)<tol,(a,b,tol)

# Integrate 1-y so the first nonzero derivative of y is not swallowed by
# cancellation. The final eight components are phi,P and three D,M pairs.
def smooth(k,phases,times):
    def rhs(t,X):
        gap,dgap,phi,P=X[:4]
        y=1-gap
        b=sqrt(y)
        I=exp(k*phi)
        D,M=X[4:7],X[7:]
        return np.r_[dgap,2*gap+P*P/(3*y*y),
                     P/b**3, k*(D@D/I-I*(M@M))/(2*b),
                     2*I*M/b,-2*D/(I*b)]
    theta=np.array(phases)
    init=np.r_[0.,0.,0.,0.,A*np.cos(theta),-A*np.sin(theta)]
    sol=solve_ivp(rhs,(0.,times[-1]),init,method='DOP853',t_eval=times,
                  rtol=2e-13,atol=1e-17,max_step=.01)
    assert sol.success
    for t,X in zip(sol.t,sol.y.T):
        dX=rhs(t,X)
        gap,dgap,phi,P=X[:4]
        y=1-gap; b=sqrt(y)
        D,M=X[4:7],X[7:]
        dD,dM=dX[4:7],dX[7:]
        I=exp(k*phi); I_dot=k*I*dX[2]
        H=-dgap/(2*y)
        H_dot=-dX[1]/(2*y)-dgap*dgap/(2*y*y)
        ri=(D**2/I+I*M**2)/(2*y*y)
        close(ri.max(),ri.min(),2e-13)
        ra=ri.sum()
        rs=P*P/(2*y**3)
        rf=5/(4*y*y)
        dra=(D@dD/I+I*(M@dM)+I_dot*(M@M-D@D/(I*I))/2)/(y*y)-4*H*ra
        drs=P*dX[3]/y**3-6*H*rs
        drf=-4*H*rf
        transfer=dX[2]*dX[3]/b**3
        close(dra+4*H*ra,-transfer,3e-13)
        close(drs+6*H*rs,transfer,3e-13)
        C=3*(H*H+1/y)-1.5-rf-ra-rs
        dC=6*H*(H_dot-1/y)-dra-drs-drf
        close(C,0,2e-12)
        close(dC,-4*H*C,2e-12)
        if phases[1]:
            close(abs(gap)+abs(phi)+abs(P),0.,3e-11)
            close(max(abs(D-A*np.cos(theta+2*t))),0.,3e-11)
            close(max(abs(M+A*np.sin(theta+2*t))),0.,3e-11)
    return sol.y

times=np.r_[.0005,.001,.002,.004,np.linspace(.01,1.2,121)]
for k in (.7,1.5,3.):
    smooth(k,[0.,pi/3,2*pi/3],times)
    Y=smooth(k,[0.,0.,0.],times)
    c=k/4
    lead=c*c/36
    ratio=Y[0,:4]/times[:4]**4/lead
    close(Y[2,0]/times[0]**2/(c/2),1.,2e-6)
    close(ratio[0],1.,3e-6)
    assert np.all(np.diff(abs(ratio-1))>0)
    assert Y[0,-1]>0 and Y[1,-1]>0
    print('G1-G3 k=%g quartic coefficient %.10g predicted %.10g'%(k,lead*ratio[0],lead))

# Verify C' for states away from the constraint surface as well.
rng=np.random.default_rng(3348)
for _ in range(80):
    y,H,ra,rs=rng.uniform(.5,1.7,4)
    H-=1.2
    rho=5/(4*y*y)+ra+rs
    C=3*(H*H+1/y)-1.5-rho
    Hdot=1-1/y-2*H**2-rs/3
    drho=-H*(4*rho+2*rs)
    close(6*H*(Hdot-1/y)-drho,-4*H*C,5e-14)
print('G2: 80 off-constraint derivative identities and 750 on-solution energy checks')

# v=exp(-L), L=d t^{-gamma}. Evaluate the derivative ratio with
# logarithmic scaling, even when v rounds to zero in floating point.
c=.08
for p in (2.125,2.25,2.5,3.,4.,5.,8.,12.):
    gamma=2/(p-2)
    d=max(2*p,(2*gamma*gamma/c)**(1/(p-2)))
    for t in np.geomspace(.01,.5,24):
        L=d*t**(-gamma)
        Lp=-gamma*L/t
        Lpp=gamma*(gamma+1)*L/t**2
        R=(Lp*Lp-Lpp)*exp(-p*log(L))
        explicit=gamma**2*d**(2-p)-gamma*(gamma+1)*d**(1-p)*t**gamma
        close(R,explicit,2e-13)
        assert R<c and L>p
print('G6: 192 scaled lower-solution ratios; no nonunique ODE selection')

# In the cutoff regime P and b^4 rho_A are constants. The scaled
# quadratures below use arbitrary positive values to check the asymptotics.
for P,em in ((.07,.2),(.3,.125),(.55,.06)):
    def speed_factor(b):
        return sqrt(P*P/6+(1.25+em)*b*b/3-b**4+.5*b**6)
    errors=[]
    for b in (1e-3,1e-4,1e-5,1e-6):
        tleft=b**3*quad(lambda u:u*u/speed_factor(b*u),0.,1.)[0]
        etaleft=b*b*quad(lambda u:u/speed_factor(b*u),0.,1.)[0]
        ratios=[speed_factor(b)*sqrt(6)/P,3*P*tleft/(sqrt(6)*b**3),
                2*P*etaleft/(sqrt(6)*b*b)]
        errors.append(max(abs(q-1) for q in ratios))
    assert errors[-1]<1e-9 and np.all(np.diff(errors)<0),errors
    print('G9 P=%g max normalized speed, time and conformal-time error %.4g'%(P,errors[-1]))

