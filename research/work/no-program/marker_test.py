"""NT25–42. Finite spin sectors, a physical marker, and the scaled resolvent."""
import itertools
from math import tanh,sqrt,exp
import numpy as np
from scipy.linalg import expm,solve,eigh
p,q=2/3,1/3
v=p-q
c=v/p
def near(a,b,tol=2e-11):
    np.testing.assert_allclose(a,b,atol=tol,rtol=tol)
def colored(n):
    # 0 and 1 are low colours, 2 high. Symmetric microcanonical transitions.
    def high(a):return a==2
    states=[s for s in itertools.product((0,1,2),repeat=n)
            if sum(high(s[j])!=high(s[j-1]) for j in range(n))==2]
    index={s:i for i,s in enumerate(states)}
    assert len(states)==n*(2**n-2)
    Q=np.zeros((len(states),)*2)
    K=np.zeros((len(states),n-1))
    for i,s in enumerate(states):
        K[i,s.count(2)-1]=1
        for j in range(n):
            if high(s[j-1])==high(s[(j+1)%n]):continue
            for a in ((0,1) if high(s[j]) else (2,)):
                Q[i,index[s[:j]+(a,)+s[j+1:]]]=1/6
    Q-=np.diag(Q.sum(1))
    L=np.diag(np.full(n-2,q),1)+np.diag(np.full(n-2,p),-1)
    L-=np.diag(L.sum(1))
    U=K.T/K.sum(0)[:,None]
    near(Q,Q.T);near(Q@K,K@L);near(U@Q,L@U)
    full=U[-1]@expm(3*n*Q)
    reduced=expm(3*n*L)[-1]
    near(full,reduced@U)
    near(abs(full-1/len(full)).sum(),abs(reduced-K.mean(0)).sum())
    print('colours N=%d states=%d TV=%.8f'%(n,len(states),.5*abs(full-1/len(full)).sum()))

def island(n):
    states=[(i,k) for i in range(n) for k in range(1,n)]
    index={s:j for j,s in enumerate(states)}
    Q=np.zeros((len(states),)*2)
    pi=np.zeros(len(Q))
    for row,(i,k) in enumerate(states):
        pi[row]=(q/p)**(k-1)
        for step,rate in ((1,q),(-1,p)):
            if not 1<=k+step<n:continue
            for j in (i,(i-step)%n):Q[row,index[j,k+step]]=rate/2
    pi/=pi.sum()
    Q-=np.diag(Q.sum(1))
    near(pi@Q,np.zeros(len(Q)))
    return Q,pi

def green(n,s):
    # diagonal inverse via Schur recursion. For s=0 remove the stationary pole.
    j=np.arange(n);j=np.minimum(j,n-j)
    b=np.cos(np.pi*j/n)**2*p*q
    a=s+p+b*0
    for _ in range(n-3):a=s+p+q-b/a
    z=s+q-b/a
    if s==0:
        # zero mode: diagonal group inverse=sum of squared right tails/resistance
        r=q/p
        k=np.arange(1,n-1)
        z[0]=1.
        g=1/z
        g[0]=np.sum(r**k*(1-r**(n-1-k))**2/(p*(1-r**(n-1))**2))
        return g.mean()
    return (1/z).mean()
def LT(n,s,rate):
    pi=c/(1-(q/p)**(n-1))/n
    return pi/(s*(1/rate+green(n,s)))
def check(n):
    Q,pi=island(n)
    I=np.eye(len(Q));x=I[0]
    A=np.diag(x);J=I*0+pi
    g=solve(J-Q,x)[0]-pi[0]
    near(g,green(n,0))
    for rate in [1.,3./n,.05/n]:
        R=Q-rate*A
        near(pi@solve(-R,np.ones(len(Q))),(g+1/rate)/pi[0],1.e-10)
        # the enlarged physical dynamics is a flip at rate gamma/2
        U=np.block([[Q-rate*A/2,rate*A/2],[rate*A/2,Q-rate*A/2]])
        for lag in [.1,n,n*n]:
            survival=np.sum(pi@expm(lag*R))
            prob=np.r_[pi,pi*0]@expm(lag*U)
            near(prob[len(pi):].sum(),(1-survival)/2)
            near(.5*np.abs(prob-np.r_[pi,pi]/2).sum(),survival/2)
        for lam in [.02,.4,3.]:
            s=lam/n**2
            near(solve(s*I-Q,x)[0],green(n,s))
            near(rate*pi@solve(s*I-R,x),LT(n,s,rate))
    print('N=%d direct marker, mean and all Fourier modes checked'%n)
def limit(lam,g):
    z=sqrt(lam/q)
    return 1/(lam/(c*g)+z/tanh(z))
def survival(u):
    if u==0:return 1.
    return 8/np.pi**2*sum(exp(-np.pi**2*q*j*j*u/4)/(j*j) for j in range(1,402,2))
def run():
    for n in (4,5,6):colored(n)
    for n in (4,6,9):check(n)
    previous=None
    for n in (64,256,1024):
        pi=c/(1-(q/p)**(n-1))/n
        err=[]
        for lam in (.1,1.,4.):
            for g,rate in ((float('inf'),1.),(1.5,1.5/n)):
                err.append(abs(LT(n,lam/n**2,rate)-limit(lam,g)))
                mean=(green(n,0)+1/rate)/pi/n**2
                err.append(abs(mean-(1/(3*q)+1/(c*g))))
            rate=n**(-2)
            err.append(abs(LT(n,lam*rate/n,rate)-c/(c+lam)))
        print('N=%d max Laplace or mean error %.9f'%(n,max(err)))
        # Convergence test across sizes, with no asserted prefactor of 1/N.
        if previous is not None: assert np.all(np.array(err)<.4*previous)
        previous=np.array(err)
    assert np.max(previous)<.01
    for u in [.125,.25,.5,1,2,3,4]:
        print('u=%.3f not refreshed %.9f diff from old %.9f'%(u,survival(u),(1-survival(u))/2))
if __name__=='__main__':run()
