"""Independent instances for E. Error and energy measured on complete density matrices."""
import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import entr,logsumexp
import runpy
from pathlib import Path
base=runpy.run_path(str(Path(__file__).with_name('start-cost.py')))
randomunitary,norm,rng=(base[k] for k in ['randomunitary','norm','rng'])
from math import pi
def peak(g):
    fun=lambda z:np.tanh(z)/z*np.sin(g*z)**2
    q=minimize_scalar(lambda x:-fun(x),bounds=(0,pi/(2*g)),method='bounded',options={'xatol':1e-12})
    return q.x,fun(q.x)
def l(e):return (.5*np.sqrt(4*e-3*e*e)+.5*e)
def S(X):return sum(entr(np.maximum(0,np.linalg.eigvalsh(X))))
def h(x):return entr(x)+entr(1-x)
if __name__=='__main__':
    for j in range(140):
        n=rng.integers(2,11)
        g=rng.uniform(.3,4)
        z,K=peak(g)
        w=rng.dirichlet(np.ones(n))
        e=np.log(w)
        u=w**(1j*g)
        p=rng.dirichlet(np.ones(n))
        X=randomunitary(n)
        P=[np.outer(x,x.conj()) for x in X.T]
        A=np.array(P)*p[:,None,None]
        B=A*u[None,:,None]*u.conj()[None,None,:]
        rho=A.sum(axis=0)
        sig=B.sum(axis=0)
        Delta=norm(rho-sig)
        V=sum(norm(x-y) for x,y in zip(A,B))
        prob=sum(np.trace(x@y).real for x,y in zip(P,B))
        assert Delta-1e-12<=V<=Delta+l(1-prob)+1e-11
        assert sum(norm(x-y) for x,y in zip(np.array(P)/n,B/(n*p[:,None,None])))**2<=1-sum(np.trace(x@y).real for x,y in zip(P,B/(n*p[:,None,None])))+1e-11
        A0=sum(entr(rho.diagonal().real))-S(rho)
        D=-S(rho)-e@rho.diagonal().real
        assert D>=A0-1e-12 and A0>=np.log(2)-h((1-Delta)/2)-1e-12
        d,V0=np.linalg.eigh(rho-sig)
        test=(V0*np.sign(d))@V0.conj().T
        op=(test-u.conj()[:,None]*test*u)/2
        assert abs(np.trace(rho@op).real-Delta)<1e-12
        for a in (.02,.3,.8,1.3):
            Z=logsumexp(np.linalg.eigvalsh(np.diag(e)+a*op))
            top=np.log(np.exp(a)-a+a*a*(K-1)/2)
            assert a*Delta-D-1e-12<=Z<=top+1e-12
    for g in (.45,.7,1.,2.,3.,8.):
        z,K=peak(g)
        v=2e-4
        t=np.tanh(z)
        b=v/np.sin(g*z)
        price=h((1+t)/2)-h((1+np.hypot(t,b))/2)
        assert abs(price/(v*v)*2*K-1)<2e-5
        print(f'g={g:.2f}; z={z:.7f}, leading D/v^2={1/(2*K):.8f}')
    print('E: 140 instances, 560 log-partition checks and six small-contrast tests OK.')

def quartic_checks():
    """E9-E10. Block exponentials give Taylor coefficients without differencing."""
    from scipy.linalg import expm
    from scipy.optimize import brentq
    rng_q=np.random.default_rng(42309)
    tests=0
    for g in (.42, .8, 1.3, 2.5):
        z=brentq(lambda y:2*g/np.tan(g*y)-1/y+2/np.sinh(2*y),
                 1.e-5,pi/(2*g))
        q=np.sin(g*z)
        K=q*q*np.tanh(z)/z
        c4=q**4*(np.tanh(z)-z/np.cosh(z)**2)/(8*z**3)
        assert c4>0
        s0=np.kron(np.array([[0.,1.],[1.,0.]]), np.eye(3))
        r=rng_q.normal(size=(6,6))+1j*rng_q.normal(size=(6,6))
        r=(r+r.conj().T)/5
        e0=np.repeat([z,-z],3)
        direction=rng_q.normal(size=6)
        for eps in (0.,.05,.02,.01,.005,.002):
            rot=expm(1j*eps*r)
            S0=rot@s0@rot.conj().T
            e=e0+eps*direction
            e=e-logsumexp(e)
            w=np.exp(e)
            diff=e[:,None]-e[None,:]
            B=1j*np.sin(g*diff/2)*S0
            C=S0*(1-np.exp(-1j*g*diff))/2
            twist=np.exp(1j*g*e/2)
            assert np.max(abs(B-twist[:,None]*C*twist.conj()))<1.e-12
            block=np.kron(np.eye(6),np.diag(e))+np.kron(np.eye(6,k=1), B)
            M=expm(block)
            coeff=np.array([np.trace(M[:6,j*6:j*6+6]) for j in range(6)])
            assert abs(coeff.imag).max()<1.e-10
            coeff=coeff.real
            loss=K-2*coeff[2]
            dd=abs(diff)/2
            factor=np.tanh(dd)/np.where(dd>0,dd,1)*np.sin(g*dd)**2
            assert abs(loss-np.sum(w[:,None]*(K-factor)*abs(S0)**2))<1.e-10
            assert abs(coeff[3]) < 5*loss+1.e-10
            assert abs(coeff[4]-K*K/8+c4)+abs(coeff[5]) < 5*np.sqrt(max(0,loss))+1.e-10
            if eps==0:
                assert abs(loss)+abs(coeff[3])+abs(coeff[4]-K*K/8+c4)+abs(coeff[5])<1.e-10
            tests+=1
        for u in (.02, .01):
            length=np.hypot(z,u*q)
            v=u*q*q*np.tanh(length)/length
            logF=np.log(np.cosh(length)/np.cosh(z))
            price=u*v-logF
            assert abs(price-v*v/(2*K)-c4*v**4/K**4)<u**6+5.e-15
            E=np.array([z,-z])
            A=np.diag(E-logsumexp(E))
            phase=np.exp(1j*g*E)
            B=np.array([[0.,1.],[1.,0.]])*(1-phase.conj()[:,None]*phase)/2
            rho=expm(A+u*B-logF*np.eye(2))
            assert abs(norm(rho-phase[:,None]*rho*phase.conj())-v)<1.e-11
            assert abs(-S(rho)-np.trace(rho@A)-price)<1.e-11
    print('E9-E10: %d block-exponential coefficient checks and 8 tilted qubit checks passed.'%tests)


if __name__=='__main__':
    quartic_checks()
