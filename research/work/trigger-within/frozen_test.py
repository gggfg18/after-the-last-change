"""Checks for D. Physical coordinates and both classical continuations."""
from math import cos, exp, hypot, log, pi, sin, sqrt
import numpy as np
from numpy.linalg import norm
from scipy.integrate import quad, solve_ivp
from scipy.special import expit

omega = 2.3
I = np.eye(3,dtype=complex)
H = np.array([[1,1],[1,-1]],dtype=complex)/sqrt(2.)
U0 = I.copy()
U0[:2,:2]=H
U1 = I[[1,0,2]]
U2 = I[[2,0,1]]
H2 = I.copy()
H2[1:,1:] = H
U3 = H2@U2
G1 = np.array([[0,-1j,0],[1j,0,0],[0,0,0]])*pi/4
G2 = pi/2*(I-I[[2,1,0]])
G3 = pi/2*(I-H2)
edges=((.8,.7,U0,G1),(-.7,-.8,U1,G2),(-.85,-.9,U2,G3))
W = [(*edge,*np.linalg.eigh(edge[-1])) for edge in edges]
T0=np.diag([0.,1.,0.])

def smooth(t):
    if t<=0:return 0.,0.,0.
    if t>=1:return 1.,0.,0.
    # All evaluated transition derivatives vanish to machine precision here.
    if min(t,1-t)<.001:return (0. if t<.5 else 1.),0.,0.
    z=1/(1-t)-1/t
    d=1/(1-t)**2+1/t**2
    dd=2/(1-t)**3-2/t**3
    r=expit(z)
    a=expit(-z)*r
    return r,a*d,a*(dd+(1-2*r)*d*d)

def change(q):
    # U, L=i U' U*, L' (generators in the physical ports).
    for x,y,U,G,w,V in W:
        if q>=x:return U,0*I,0*I
        if q>y:
            r,a,b=smooth((q-x)/(y-x))
            return ((V*np.exp(-1j*r*w))@V.conj().T@U,
                    G*(a/(y-x)),G*(b/(y-x)**2))
    return U3,0*I,0*I

def field(q,eta):
    r,a,_=smooth((.48-abs(q))/.14)
    return (omega*q*q+eta)*r,2*omega*q*r-(omega*q*q+eta)*a*np.sign(q)/.14

def F(x):
    return x*log(x)**2 if x>0 else 0.

def quadratic(b,M):
    return np.vdot(b,M@b).real

# Real canonical coordinates ordered by pairs, not by coordinate type.
def state(q,p,b):
    return np.r_[q,p,sqrt(2)*np.column_stack((b.real,b.imag)).ravel()]
def parse(y):
    return y[0],y[1],(y[2::2]+1j*y[3::2])/sqrt(2)
def phi(y):
    q,p,a=parse(y)
    U,L,_=change(q)
    b=U@a
    return state(q,p-quadratic(b,L),b)
def constraint(y,absorb,eta,physical):
    q,p,a=parse(y)
    if physical:
        U,L,_=change(q)
        p+=quadratic(a,L)
        a=U.conj().T@a
    r=hypot(q,p)
    return -p*F((r+q)/2 if absorb else r)+field(q,eta)[0]*(abs(a[1])**2-.5)
def jac(fun,y,scale):
    def diff(e):
        return (fun(y-2*e)-8*fun(y-e)+8*fun(y+e)-fun(y+2*e))/12
    return np.array([diff(e) for e in np.eye(len(y))*scale]).T/scale

def check_canonical():
    rng=np.random.default_rng(18)
    J=np.kron(np.eye(4),[[0.,1.],[-1.,0.]])
    for q in [.94,.776,.745,.723,.41,.08,-.07,-.38,-.73,-.751,-.86,-.876,-.89,-.94]:
        y=rng.normal(size=8)*.24
        y[0],y[1]=q,.45
        A=jac(phi,y,2e-6)
        assert norm(A.T@J@A-J)<2e-6
        for absorb in (True,False):
            source=lambda z:constraint(z,absorb,.61,False)
            physical=lambda z:constraint(z,absorb,.61,True)
            assert abs(source(y)-physical(phi(y)))<1e-11
            x=A@J@jac(source,y,4e-7)
            z=J@jac(physical,phi(y),4e-7)
            assert norm(x-z)/max(1,norm(x),norm(z))<1e-6
    print('D1-D4: 14 symplectic Jacobians and 28 transformed vector fields passed')

def integrate(alpha,eta,dwell):
    # Solve b and P directly on the p=0, I2=1/2 history. The passed
    # coordinate is s for the incoming branch and s-D for the outgoing.
    def pos(t):
        if t==0:return 0.
        return (-1 if t>0 else 1)*exp(-1/abs(t))
    def rhs(t,z):
        q=pos(t)
        dq=-F(abs(q))
        U,L,Lp=change(q)
        b=z[1:]
        h,hp=field(q,eta)
        T=U@T0@U.conj().T
        Tp=-1j*(L@T-T@L)
        # Partial q derivative at fixed physical momentum and ports.
        dP=-dq*quadratic(b,Lp)-hp*(quadratic(b,T)-.5)-h*quadratic(b,Tp)
        return np.r_[dP,-1j*(dq*L+h*T)@b]
    z=np.array([0.,np.exp(-1j*alpha),0.,0.],complex)
    t0=0.
    values={}
    times=[.93,.758,.64,.419,.2,.0,-.25,-.411,-.756,-.825,-.878,-.93]
    # Force the integrator to enter every compactly supported mixing region.
    for j,q in enumerate(times):
        t=0. if q==0 else (1 if q>0 else -1)/log(abs(q))
        if j:
            sol=solve_ivp(rhs,(t0,t),z,rtol=3e-11,atol=3e-13,
                          method='DOP853',max_step=.125)
            assert sol.success
            z=sol.y[:,-1]
        b=z[1:]
        U,L,_=change(q)
        a=U.conj().T@b
        assert abs(abs(a[1])**2-.5)<1e-9
        assert abs(norm(b)-1)<1e-9
        assert abs(z[0]+quadratic(b,L))<1e-7
        assert abs(a[0]-np.exp(-1j*alpha)/sqrt(2))<1e-8
        values[q]=b.copy()
        if q==0:
            assert abs(b[2])<1e-10
            assert abs(norm(rhs(t,z)[1:])-eta/sqrt(2))<1e-9
            for held in (0.,1.,10.,1e4):
                frozen=b.copy()
                frozen[0]*=np.exp(-1j*eta*held)
                assert abs(frozen[2])<1e-10
                assert abs(frozen[1]-np.exp(-1j*alpha)/sqrt(2))<1e-8
                if eta==0: assert norm(frozen-b)<1e-14
                if eta>0 and held==1: assert norm(frozen-b)>.1
            # Exact constant-coefficient motion on the waiting segment.
            z[1]*=np.exp(-1j*eta*dwell)
        t0=t
    return values

def check_records():
    for eta in [0.,.47]:
        # A substitution x=exp(-1/z) removes the integrable singularity.
        phase=2*quad(lambda z:field(exp(-1/z),eta)[0],0.,1/log(2),
                     points=[-1/log(u) for u in (.34,.48)],
                     epsabs=1e-12,epsrel=1e-12)[0]
        alpha=.89
        final=[]
        for D in [0.,4.3,4.3+2*pi/.47]:
            values=integrate(alpha,eta,D)
            a,b=values[-.825][1:]
            angle=phase+eta*D
            assert abs(a-np.exp(-1j*alpha)/sqrt(2))<1e-8
            assert abs(b/a-np.exp(-1j*angle))<1e-8
            assert abs(abs(values[-.93][2])**2-(1-cos(angle))/2)<1e-8
            final.append(values[-.825])
        assert norm(final[1]-final[2])<1e-8
        if eta==0:assert norm(final[0]-final[1])<1e-8
        else:assert norm(final[0]-final[1])>.5
    for eta in [1.,.01,1e-5,1e-10]:
        D=.87/eta
        assert abs(sin(eta*D)-sin(.87))<1e-14
    for z in [.01,.04,.3,1.,15.]:
        q=-exp(-1/z)
        assert abs(q/z**2+F(abs(q)))<1e-13
        assert F((abs(q)+q)/2)==0.
    print('D3-D8: 6 full histories, 72 physical snapshots, phase alias, slow limit and distinct continuations passed')

if __name__=='__main__':
    check_canonical()
    check_records()
