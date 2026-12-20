"""Independent diagnostics for classical balances, noisy second jets and the complex bound."""
import json
from pathlib import Path
from math import pi,exp,sqrt
import numpy as np
from scipy.linalg import eigh
from scipy.special import ndtr
from scipy.integrate import quad,solve_ivp
from readers import bump,frequencies
base=Path(__file__).resolve().parent
def dynamics():
    for gamma in (.35,1,4/3,2,5.2):
        # Check contraction integral using the substitution x=t^2.
        j=quad(lambda t:2*t*exp(-1.5*gamma*t*t)/sqrt(-np.expm1(-3*gamma*t*t)),0,np.inf)[0]
        assert abs(j-pi/(3*gamma))<1e-11
    def decaying(t,x):
        a,H,m,X=x
        return [H*a,-m/2,-(1+3*H)*m,m]
    s=solve_ivp(decaying,[0,7],[1.,1.,5.,0.],rtol=1e-12,atol=1e-14,method='DOP853')
    a,H,m,X=s.y
    r=np.max(abs(3*H**2+2-X-m))
    assert s.success and r<1e-10 and max(abs(H-2/(5*np.exp(s.t)-3)))<1e-11
    assert max(abs(a-((5-3*np.exp(-s.t))/2)**(2/3)))<2e-10
    for L in (0.,.4):
        u=np.geomspace(.06,4,64)
        f=np.exp(-1/u**2);rho=3*f*(2*L+f)
        rp=4*f/u**3
        assert min(rp)>0 and rp[0]>2*rho[0]
        assert max(abs(3*(L+f)**2-3*L*L-rho))<2e-14
    print('Classical balance, endpoint examples and integral PASS; max constraint',r)
def win_probability(v,sig):
    r=sig*sig/(v+sig*sig)
    z=np.log1p(v/sig**2)*((v+sig*sig)/v)
    return .5+ndtr(sqrt(z))-ndtr(sqrt(z*r))
def experiments(n=32768,L=96):
    x=np.arange(n)*L/n
    u=np.fft.fftfreq(n,L/n)*2*pi
    w=frequencies(u)
    def V(f):return np.sum(abs(np.fft.fft(f))**2*w)
    f=bump(x)
    scale=V(f)
    noise=[]
    for T in (1.5,3.,5.,8.,9.):
        vs=[]
        for lam,a in ((2,1.),(1,1.5)):
            g=f*np.exp(-lam*x)
            sig=a*f/np.sinh(.5*lam*(x+T))**2
            v=V(sig)/scale;mix=(V(g+sig)-V(g))/V(g)
            assert v>0 and mix>0
            if T>=8:
                d=4*a*exp(-lam*T)
                assert abs(v*scale/V(g)/d**2-1)<.001 and abs(mix/(2*d)-1)<5*exp(-lam*T)
            vs.append([v,mix])
        noise.append(dict(T=T,v=vs[0][0],c=vs[1][0],m=vs[0][1],p=[win_probability(vs[0][0],10**(-8+.25*i)) for i in range(33)]))
    return noise
def complex_check():
    rng=np.random.default_rng(89)
    x=np.arange(32768)*64/32768
    u=np.fft.fftfreq(len(x),64/len(x))*2*pi
    w=frequencies(u);mu=(w+u)*.5
    f=np.array([bump(x-(i%4)*.25)*np.cos((1+i*1.75)*x) for i in range(10)])
    def gram(f,weight):
        a=np.fft.ifft(f,axis=-1)*sqrt(len(x))
        return (a.conj()*weight)@a.T
    M=gram(f,(1+u*u)*mu)/(6*pi)
    g,U=eigh(M.real)
    R=U/np.sqrt(g)
    M=R.T@M@R
    assert np.max(abs(M.real-np.eye(10)))<1e-11
    def root(M):
        v,q=eigh(M)
        assert min(v)>-1e-12
        return (q*np.sqrt(np.maximum(0,v)))@q.conj().T
    for a in (1,1.5,3.,5.,7.):
        D=R.T@gram(f/np.sinh(a+x),mu)@R/(6*pi)
        d=16*sqrt(2)*exp(-2*a)*sum(exp(-2*j*a)*(3+4*j)**.25 for j in range(50))**2
        assert d<71*exp(-2*a)
        err=np.linalg.norm(root(M)-root(M-D),ord=2)
        assert err<17*d
        z=rng.normal(size=(10,300))+1j*rng.normal(size=(10,300))
        form=lambda A:(z.conj()*(A@z)).sum(axis=0).real
        ratio=max(form(D)/np.sqrt(form(M)*form(np.eye(10))))
        assert ratio<d
        print('alpha',a,'tested quadratic ratio',ratio,'sqrt diff',err,'bound',17*d)
if __name__=='__main__':
    dynamics()
    data=experiments()
    high=experiments(65536,128)
    assert max(abs(a['v']/b['v']-1) for a,b in zip(data,high))<1e-9
    print('Probe test at hT=3; v and P(sigma=0.001)',data[1]['v'],data[1]['p'][20])
    (base/'extra.json').write_text(json.dumps(data,indent=2),'utf8')
    complex_check()

