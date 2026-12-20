"""Wold projection, optimal energy, finite triangular dual."""
import numpy as np
from scipy.linalg import svdvals,toeplitz,eigvalsh
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
pi=np.pi
def prediction(n,lag,p):
    # initial head amplitudes p at delays 0,...,deg
    a=np.zeros((len(p)+n+lag,n+1),complex)
    for j in range(n):
        a[j:j+len(p),j]=p[::-1]
    a[n+lag:,n]=p[::-1]
    b=a[:,n]
    return np.linalg.norm(b-a[:,:n]@np.linalg.lstsq(a[:,:n],b,rcond=None)[0])**2
for p in [np.array([1,-1j])/np.sqrt(2), np.array([1,.3j,.1])/np.sqrt(1.10)]:
    for lag in range(4):
        target=np.linalg.norm(p[:lag+1])**2
        v=np.array([prediction(n,lag,p) for n in (2,8,32,128)])
        assert max(np.diff(v))<1e-12 and v[-1]>=target-1e-12
        assert v[-1]-target<.004
        if p.size==2 and lag==0:assert abs(v[-1]-130/258)<1e-12
print('E1-5 finite projections: 32. Equal-mass delays 0 and 1, joint clearance .5 then 1.')
def reciprocal(L,b):
    # exponential of minus an analytic logarithm
    log=np.zeros(L+1,complex)
    log[0]=.5*(1+b*np.log(b)-(1+b)*np.log1p(b))
    for k in range(1,L+1):
        log[k]=-quad(lambda x:np.log(x+b),0,1,weight='cos',wvar=2*pi*k,epsabs=1e-13)[0]
        log[k]+=1j*quad(lambda x:np.log(x+b),0,1,weight='sin',wvar=2*pi*k,epsabs=1e-13)[0]
    a=np.zeros(L+1,complex)
    a[0]=np.exp(log[0])
    for k in range(1,L+1):
        a[k]=sum(j*log[j]*a[k-j] for j in range(1,k+1))/k
    return toeplitz(a,[a[0]]+[0]*L)
def dual(L,h):
    return min(1.,minimize_scalar(lambda y:(h+np.exp(y))*svdvals(reciprocal(L,np.exp(y)))[0]**2,
                                 bounds=(-17,7),method='bounded').fun)
for b in [.0001,.05,.1,.25,1,10]:
    z=np.log1p(1/b)
    h=1/z-b
    r=np.exp(1+b*np.log(b)-(1+b)*np.log1p(b))/z
    assert abs(r-dual(0,h))<1e-9
for L in (0,1,2,3,5,9):
    d=np.arange(L+1)
    t=1/(d[:,None]-d[None,:]+np.eye(L+1))-np.eye(L+1)
    gap=eigvalsh(pi*np.eye(L+1)-1j*t)[0]
    h=gap/(2*pi)
    a=dual(L,h)
    b=dual(L,h*.75)
    assert a>.9999999 and b<.99999
    print('E6-8 lag %d  threshold %.9f  scores at 75%%, 100%%  %.8f %.8f'%(L,gap,b,a))

for L in [0,1,2,5,10]:
    prev=0
    for b in [1e-4,.001,.01,.1,1.,10.]:
        _,s,vh=np.linalg.svd(reciprocal(L,b))
        g=vh[0].conj()
        assert abs(sum(g))>1e-6 and (L==0 or s[0]>s[1])
        f=lambda x:abs(np.polynomial.polynomial.polyval(np.exp(2j*pi*x),g))**2/(x+b)
        z=quad(f,0,1,epsabs=1e-12)[0]
        h=1/z-b
        assert h>prev and abs(h-quad(lambda x:x*f(x),0,1)[0]/z)<1e-10
        if b in [.01,.1]:assert abs(dual(L,h)-s[0]**2/z)<5e-9
        prev=h
print('E11 maximal singular directions, strictly increasing budgets: 30 samples.')

for L in [0,1,2,4]:
    d=np.arange(L+1)
    t=1/(d[:,None]-d[None,:]+np.eye(L+1))-np.eye(L+1)
    vals,V=np.linalg.eigh(.5*np.eye(L+1)+1j*t/(2*pi))
    h=vals[0]
    p=V[:,0]
    var=quad(lambda x:(x-h)**2*abs(np.polynomial.polynomial.polyval(np.exp(2j*pi*x),p))**2,0,1)[0]
    delta=.001
    r=dual(L,h-delta)
    assert abs(2*var*(1-r)/delta**2-1)<.01
    print('E12 lag=%d, variance %.9f, quadratic error ratio %.6f'%(L,var,2*var*(1-r)/delta**2))
