"""Independent checks of energy cost in units hbar/tau."""
import numpy as np
from scipy.optimize import brentq
pi=np.pi
P=2*pi
def once(N,D,verify=False):
    m=N+1
    grid=P*np.arange(m)/m
    a=brentq(lambda a:D*np.mean(1/(grid+a))-1,D/m,D+1e-10,xtol=1e-14)
    x=a+grid
    if verify:
        k=np.arange(-N,N+1)
        mat=np.exp(1j*x[:,None]*k)
        lam=1/np.mean(x**-2)
        y=np.r_[x+lam/x,1-lam/x**2]
        S=np.vstack((mat,1j*k*mat))
        coeff=np.linalg.lstsq(S,y,rcond=None)[0]
        assert np.max(abs(S@coeff-y))<1e-9
        t=np.linspace(1.e-6,x[-1]+P*2,4101)
        h=t+lam/t-(np.exp(1j*t[:,None]*k)@coeff).real
        assert min(h)>-2.e-9
        v=np.exp(-1j*np.outer(x,np.arange(m)))/np.sqrt(m)
        assert np.linalg.norm(v.conj().T@v-np.eye(m))<1e-9
        e=np.linalg.eigvalsh(np.diag(x)-D*np.outer(v[:,-1],v[:,-1].conj()))
        assert abs(e[0])<1e-9 and e[1]>0
    return x.mean()
def keep(D):return pi+D/2+D*D/(12*pi) if D<P else D+P**2/(6*D)
def trial(N,D,verify=True):
    phase=(D+P*np.arange(1,N+2)/(N+1))%P
    x=[];w=[]
    for y in phase:
        if y>=D:
            x.append(y);w.append(1.)
        else:
            l=y+P*np.floor((D-y)/P)
            r=l+P
            b=l*(r-D)/(P*D)
            if b>1.e-13:x.append(l);w.append(b)
            if 1-b>1.e-13:x.append(r);w.append(1-b)
    x=np.array(x);w=np.array(w)/(N+1)
    if verify:
        v=np.sqrt(w[:,None])*np.exp(-1j*np.outer(x,np.arange(N+1)))
        assert np.linalg.norm(v.conj().T@v-np.eye(N+1))<1e-8
        lam=np.linalg.eigvalsh(np.diag(x)-D*(v[:,1:]@v[:,1:].conj().T))
        assert lam.min()>-2e-9
        z=np.linalg.eigvalsh((v[:,1:].conj().T/x)@v[:,1:])
        assert z.max()<=1/D+1e-8
    return x@w
for D in [.05,.4,1.,pi,P,8.,12.73,50.]:
    assert abs(once(1,D)-(D+np.hypot(D,pi))/2)<1.e-10
    for N in [1,2,3,5,11,21]:
        e=once(N,D,True)
        assert e<=trial(N,D)+1.e-8 if N==1 else e<=D+pi
    print('D=%8.4f once(1) %.8f, keep(infty) %.8f'%(D,once(1,D),keep(D)))
    for N in [1,2,5,11,24,49,119,500,1100]:
        diff=keep(D)-trial(N,D,N<=49)
        h=P/(N+1)
        assert diff>=np.floor(min(D,P)/h)*h**3/(6*D*P)-5e-11
        if D>=P: assert abs(diff-h*h/(6*D))<1e-10
print('E1-10 Hermite tangency, weighted inverse Gram, grid, contact tolerance passed.')
rng=np.random.default_rng(21313)
eps=.17;L=201
d=int(np.ceil(4*np.log(8*L)/eps))
phases=rng.uniform(0,P,d)
gram=np.exp(-1j*np.outer(np.arange(L),phases))/np.sqrt(d)
gamma=gram@gram[0].conj()
assert np.max(abs(gamma[1:])**2)<eps
rho=gram.conj().T@gram/L
assert (np.linalg.norm(rho,'fro')**2<=(1+(L-1)*eps)/L)
print('E11-13 sample, distinct phases %d, horizon %d, max single failure %.7f'%(d,L-1,np.max(abs(gamma[1:])**2)))
