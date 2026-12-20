"""Reproduce the numerical parts of One-Record. No network or file input needed."""
from pathlib import Path
import json,sys,math
import numpy as np
from scipy.linalg import expm
from scipy.special import roots_legendre
from dynamics import history,finite_chain,half_line,near
from frequency import check

def close_span(s,maps):
    # Exact small-integer example, orthonormal basis by SVD.
    x=np.asarray(s,dtype=float).reshape(-1,1)
    for k in range(len(s)+1):
        y=np.column_stack([x]+[M@x for M in maps])
        Q,d,V=np.linalg.svd(y,full_matrices=False)
        n=np.sum(d>1e-10)
        if n==x.shape[1]:return Q[:,:n]
        x=Q[:,:n]
    raise ValueError('subspace did not close')

def probes():
    # Unnormalised Bloch vectors [norm, x, y, z], omega=1.
    x=np.array([1,1,0,0]); f=np.array([1,0,0,1])/2
    L=np.array([[0,0,0,0],[0,0,-1,0],[0,1,0,0],[0,0,0,0]])
    M=np.array([[1,0,0,0],[0,1,0,0],[0,0,0,-1],[0,0,1,0]])
    checks=[]
    for maps in [[L],[L,M]]:
        X=close_span(x,maps)
        Y=close_span(f,[A.T for A in maps]).T
        checks.append([X.shape[1],Y.shape[0],float(np.linalg.norm(Y@L@X))])
    assert checks[0][-1]<1e-12 and checks[1][-1]>0.99
    for t in np.linspace(0,13,121):
        near(f@expm(t*L)@x,.5)
        near(f@M@expm(t*L)@x,(1+np.sin(t))/2)
    return dict(without_then_with_reader_rotation=checks)

def cones():
    rng=np.random.default_rng(83594)
    mx=0.
    for _ in range(1000):
        a=rng.uniform(.01,40)
        length=a*rng.uniform(.001,50)
        pts=np.sort(np.r_[0.,length,rng.uniform(0,length,8)])
        def read(pts):return a*np.minimum(np.pi,np.diff(pts)/a).sum()
        r=read(pts)
        assert r<=length+1e-10
        m=math.ceil(length/(a*np.pi))
        refined=np.unique(np.r_[pts,np.linspace(0.,length,m+1)])
        mx=max(mx,near(read(refined),length))
        x,y,z=np.sort(rng.uniform(1,5,3))
        def stretch(v):return np.interp(v,[0,x,y,z],[0,x,z,z+1])
        near(stretch([0,x,y]),[0,x,z])
    return dict(tests=1000,max_absolute_error=mx)

def grav():
    # c=hbar=1. No claim on stability, noise or semiclassical validity.
    worst=0.
    for L in [4,6,12,72,256,1024]:
        for k in (.01,1.,math.pi,10.):
            a=(k*(L+20/240)/(3*np.pi**2))**.5
            rho=(L+20/240)/(2*np.pi**2*a**4)
            lam=3/(2*a*a)
            worst=max(worst,near((k*rho+lam)*a*a,3),near(k*rho*a*a,lam*a*a))
            h=np.arange(L)
            near(h+(L-1-h)+1,L)
            near((2*h.mean()+1),L)
            m=3;E=(L-1)/a
            n=2/(k*a*a*(m+E))
            near(n*(m+E)*2*np.pi**2*a**3,4*np.pi**2*a/k)
            near((k*n*(m+E)+1/a**2)*a*a,3)
    return dict(max_residual=worst)

def modes():
    # Check radial normalisation and cancellation of the higher modes for a
    # smooth compact test in the supercritical interval. See methods.md.
    from scipy.linalg import expm
    z,w=roots_legendre(256)
    n=np.arange(1,61)
    A=np.sin(np.pi/2*(z[:,None]+1)*n)
    near(A.T@(A*w[:,None]),np.eye(len(n)))
    for eta in [.1,.25,.5,.95,1.]:
        a=np.diag(np.sqrt(np.arange(1.,36)),1)
        for s in [1.,np.sqrt(2.)]:
            V=expm(1j*s*np.sqrt(eta)*(a+a.T))*np.exp(-s*s*(1-eta)/2)
            near(V[0,0],np.exp(-s*s/2))
            near(V[1,1],(1-s*s*eta)*np.exp(-s*s/2))
            near(abs(V[0,1]),s*np.sqrt(eta)*np.exp(-s*s/2))
    # Periodized partition of unity and its two real first Fourier components.
    N=16384
    v=np.arange(-N,N)*2*np.pi/N
    def bump(t):
        y=1-(t/(1.3*np.pi))**2
        return np.exp(-1/np.maximum(y,1e-8))
    psi=bump(v)/sum(bump(v+2*np.pi*m) for m in range(-2,3))
    coeff=np.exp(1j*v[:,None]*np.arange(61))*(2*np.pi/N)
    co=(psi*np.cos(v))@coeff
    si=(psi*np.sin(v))@coeff
    target=np.eye(61)[1]*np.pi
    return dict(modes=60,max_cosine_difference=near(co,target),
                max_sine_difference=near(si,1j*target))

def precision():
    from scipy.stats import binom
    # L1 contraction dynamics. Survival and absorption are both visible.
    for gamma in [.25,.5,1.,2.]:
        A=np.array([[-gamma,0],[gamma,0]])
        for t in np.linspace(0,3,16):
            M=expm(A*t)
            near(np.log(np.linalg.det(M))/A.trace(),t)
            near(M[0,0],np.exp(-gamma*t))
    counts=[]
    for p in [1.,.5,.25,.125,.0625,.03125,.015625,.0078125]:
        def correct(n):
            if p==1:return 1-2**(-n-1)
            # Most powerful test for the specified simple hypotheses.
            k=math.ceil(n*math.log((1-p/2)/(1-p))/math.log((2-p)/(1-p)))
            return .5*(binom.sf(k-1,n,p)+binom.cdf(k-1,n,p/2))
        a=0;b=math.ceil(120/p)
        while b-a>1:
            c=(b+a)//2
            if correct(c)>=.9:b=c
            else:a=c
        assert 1.6/p<=b<=math.ceil(120/p) and correct(b-1)<.9<=correct(b)
        counts.append([p,b])
    return dict(survival_probability_and_minimum_N90=counts)
if __name__=='__main__':
    report={key:fn() for key,fn in [('bandwidth',check),('stationary_history',history),
            ('local_chain',finite_chain),('semi_infinite',half_line),('gravity',grav),
            ('field_modes',modes),('operational_test',probes),('light_cones',cones),('precision',precision)]}
    report['python']=sys.version.split()[0]
    print(json.dumps(report,indent=2,allow_nan=False))

