"""Cross-check A1-A9. All energies are measured from the spectral minimum."""
import numpy as np
from scipy.optimize import brentq, minimize_scalar
from fractions import Fraction as R
rng=np.random.default_rng(83435)
def probs(h,E):
    if np.mean(h)<=E: return np.ones(len(h))/len(h),np.inf
    def p(b):
        w=(h+b)**(-2)
        return w/w.sum()
    b=brentq(lambda b:p(b)@h-E,1.e-12,1.e9,xtol=1.e-15)
    return p(b),b
def fourier(h,E,M):
    r=min(M,len(h));h=h[:r]
    p,b=probs(h,E)
    w=np.exp(2j*np.pi*np.outer(np.arange(r),np.arange(M))/M)
    a=w/M**.5;psi=w*np.sqrt(p[:,None])
    assert np.allclose(a@a.T.conj(),np.eye(r),atol=3.e-12)
    assert np.max((abs(psi)**2).T@h)<=E+5e-10
    val=abs(np.diag(a.T.conj()@psi))**2
    assert np.ptp(val)<3.e-12
    formula=r/M if not np.isfinite(b) else np.sum((E+b)/(b+h))/M
    chk=minimize_scalar(lambda y:np.sum((E+np.exp(y))/(np.exp(y)+h))/M,bounds=(-34,36),method='bounded')
    assert abs(formula-val.mean())<1.e-11 and abs(formula-chk.fun)<1.e-9
    if formula<r/M-1e-7:
        inv=minimize_scalar(lambda b:b-M*formula/np.sum(1/(b+h)),bounds=(1e-12,1.e5),method='bounded')
        assert abs(E+inv.fun)<1e-7
    return formula
for M in range(2,30):
    for r in [1,M-1,M,M+4]:
        for E in [.06,1.232,3.78,12.34]:
            h=np.sort(rng.integers(0,22,size=r).astype(float));h[0]=0
            opt=fourier(h,E,M)
            assert np.sum(E/np.maximum(E,h[:M]))/M<=opt+1e-10
            w=rng.normal(size=(M*r,r))+1j*rng.normal(size=(M*r,r))
            w=np.linalg.qr(w)[0].reshape((M,r,r))
            for b in (.06,1.,30.):
                s=np.linalg.svd(w/np.sqrt(b+h),compute_uv=False)[:,0]
                assert s@s<=np.sum(1/(b+h[:M]))+1e-9
for M in (3,15,30,1000):
    w=min(.9,1-1/M)
    p=((1-w)**.5+((M-1)*w)**.5)**2/M
    assert p>.9
    if M<100:assert abs(fourier(np.r_[0.,np.ones(M-1)],.9,M)-p)<1e-11
lam=R(11,18)
wm=[R(23,60),R(1,12),R(8,15)]
wp=[R(17,60),R(7,12),R(2,15)]
w0=[R(1,3)]*3
assert all(sum(col)==1 for col in zip(w0,wm,wp))
assert 2*sum(wm[i-1]*wm[i] for i in range(3))>sum(t*t for t in wm)
def secular(w,t):
    return sum(y/(t+lam*i) for i,y in enumerate(w))-1
assert secular(w0,lam)==0
assert secular(wm,R(600295,10**6))>0 and secular(wp,R(622758,10**6))>0
assert R(600295+622758,10**6)>2*lam
def inv(q):
    z=brentq(lambda z:z*(1+z)*np.log1p(1/z)**2-q,1e-14,1e5)
    return z*(1+z)*np.log1p(1/z)-z
for q in (.5,.75,.9,.99):
    c=inv(q);u=brentq(lambda x:x*(1-np.log(x))-q,1.e-14,1.)
    M=100000
    h=np.arange(M,dtype=float)/M
    p,b=probs(h,c)
    assert q-1.e-12<sum(np.sqrt(p))**2/M<q+.0001
    print('q, coherent, invariant',q,c,u)
print("A1-A9 OK. 448 finite examples. Three-level separation uses rational signs.")
