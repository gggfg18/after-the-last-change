"""One-shot orbit. Numerical two-sided feasibility bounds and energy frontier."""
from math import pi,cosh,sinh,tanh
import json
from scipy.optimize import brentq
from scipy.integrate import quad
from numpy.linalg import eigvalsh,eigh
import numpy as np

def sandwich(G):
    # Signals are columns of S. The coordinate measurement and a dual feasible matrix.
    n=len(G)
    p,V=eigh(G)
    assert p.min()>-1e-10
    p=p.clip(0)
    S=(V*p**.5)@V.T
    q=S.diagonal()
    lo=(q**2).mean()
    choices=np.r_[0,q]
    vals=choices*q.mean()+np.maximum(1-choices[:,None]/q,0).mean(axis=1)
    hi=vals.min()
    assert hi+2e-12>=lo
    if n<=24:
        t=choices[vals.argmin()]
        Y=t*S+(S*np.maximum(0,1-t/q))@S
        assert abs(Y.trace()/n-hi)<2e-12
        for j in range(n):
            assert eigvalsh(Y-np.outer(S[:,j],S[:,j])).min()>-1e-11
    return [lo,hi]

def energies():
    out=[]
    # y=log(1+1/lambda)>0. x is phase measured in complete turns.
    def cost(y):
        a=1/np.expm1(y)
        return a*(a+1)*y-a
    for ratio in [.02,.10,.25,.50,.75,.90,.99]:
        y=brentq(lambda d:cost(d)-ratio/2,.001,30)
        a=1/np.expm1(y)
        C=a*(a+1)
        w=lambda t:C/(t+a)**2
        norm=quad(w,0,1,epsabs=1e-12,epsrel=1e-12)[0]
        E=quad(lambda t:t*w(t),0,1,epsabs=1e-12,epsrel=1e-12)[0]
        s=quad(lambda t:w(t)**.5,0,1,epsabs=1e-12,epsrel=1e-12)[0]**2
        assert max(abs(norm-1),abs(2*E-ratio),abs(s-C*y*y),abs(s-(ratio/2+a)*y))<5e-11
        out.append([ratio,s])
    return out

def relative():
    # Phase-frame effects on a single total-energy fibre, plus a true
    # stationary discrete clock. Quadrature is only a finite-section check.
    from scipy.special import roots_legendre
    u,w=roots_legendre(96)
    labels=np.arange(-8,9)
    worst=0.
    for t in [.04,.25,.5,.75,1.,1.25,2.]:
        b=min(t,1.)
        x=(u+1)*b/2
        F=np.exp(-2j*pi*x[:,None]*labels)*np.sqrt(w[:,None]*b/2)
        gram=F.conj().T@F
        assert eigvalsh(gram).max()<=1+1e-11
        correct=abs(gram.diagonal())**2/b
        worst=max(worst,float(np.max(abs(correct-b))))
    delta=.1
    h=np.linspace(1-delta,1+delta,10001)
    p=np.trapezoid(np.minimum(1.,h),x=h)/(2*delta)
    assert abs(p-(1-delta/4))<1e-10
    L=12
    labels=np.arange(L*3)
    A=np.exp(-2j*pi*np.arange(L)[:,None]*labels/L)/np.sqrt(L)
    assert np.linalg.norm(A[:,:L]-A[:,L:2*L])<1e-11
    low,high=sandwich((A.conj().T@A).real)
    assert abs(low-1/3)<1e-6 and high-low<1e-6
    return dict(max_fibre_error=worst,mean_one_delta_point_one=p,three_cycles=[low,high])

def verify_single():
    ans={}
    for key,lim in [('point',0.),('white',1.),('mixed_spectrum',.4),('cos',8/pi**2),('arc',.5)]:
        rows=[]
        for n in [8,16,64,256,512]:
            x=np.arange(n); d=x[:,None]-x
            G=dict(point=np.ones((n,n)),white=np.eye(n),mixed_spectrum=.6+.4*np.eye(n),
                   cos=np.eye(n)+.5*(abs(d)==1),arc=np.sinc(.5*d))[key]
            a,b=sandwich(G)
            assert b>=lim-1e-10
            if key in ('point','white','mixed_spectrum'):
                alpha=lim
                e=((np.sqrt(n*(1-alpha)+alpha)+(n-1)*np.sqrt(alpha))/n)**2
                assert max(abs(a-e),abs(b-e))<3e-7
            rows.append([n,a,b])
        assert abs(rows[-1][1]-lim)<.075 and abs(rows[-1][2]-lim)<.075
        ans[key]=dict(limit=lim,lower_upper=rows)
    ans['energy_ratio_pi_and_correct']=energies()
    ans['relative']=relative()
    return ans

if __name__=='__main__':
    print(json.dumps(verify_single(),indent=2))
