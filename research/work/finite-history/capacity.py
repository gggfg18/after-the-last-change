"""Finite checks of A, G and H. No simulation is used to infer an infinite-time limit."""
from math import log, exp, log1p
from itertools import combinations
import numpy as np
from scipy.optimize import linprog, brentq
from scipy.special import xlogy, rel_entr
rng=np.random.default_rng(914553)
def h(p):
    return -xlogy(p,p)-xlogy(1-p,1-p)
def d(p,q):
    return rel_entr(p,q)+rel_entr(1-p,1-q)
def weight(p,c):
    if not p or not c:return p
    if p==1:return exp(-c)
    return exp(brentq(lambda z:d(p,exp(z))-c,-(c+h(p))/p-1,log(p)))
for case in range(96):
    c=rng.uniform(.05,2.5)
    n=9
    starts=rng.integers(-7,9,n)
    ends=starts+rng.integers(0,9,n)
    I=np.argsort(ends);left=starts[I];right=ends[I]
    K=((right>=left[:,None]) & (right<=right[:,None])).astype(float)
    rates=rng.uniform(.08,.96,n)
    w=np.array([weight(p,c) for p in rates])
    assert np.max(np.abs(d(rates,w)-c))<1e-11
    Q=np.zeros(n)
    for i in range(n):Q[i]=max(0,w[i]-K[i]@Q)
    lp=linprog(np.ones(n),A_ub=-K,b_ub=-w,method='highs',options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
    assert lp.success and abs(lp.fun-Q.sum())<2e-8,(case,lp.message,lp.fun,Q.sum())
    brute=max(sum(w[i] for i in j) for k in range(1,n+1) for j in combinations(range(n),k)
              if all(right[a]<left[b] for a,b in zip(j,j[1:])))
    assert abs(brute-Q.sum())<1e-12
    if Q.sum()<=1:
        base=np.r_[Q,1-Q.sum()]
        for i,p in enumerate(rates):
            window=np.r_[K[i],0].astype(bool)
            v=base[window].sum()
            row=base if v>=p else base*np.where(window,p/v,(1-p)/(1-v))
            assert abs(row.sum()-1)<1e-11 and row[window].sum()>=p-1e-11
            assert rel_entr(row,base).sum()<=c+1e-10
print('A2 greedy = brute packing = LP, 96 nonuniform instances, closed endpoints included.')
for c in (0,log(2),log(4),log(1024)):
    for p in (.3,.5,.9,1):
        w=weight(p,c);m=int(1/w+1e-8)
        assert m*w<1+1e-9 and (m+1)*w>1-1e-9
        if m*p>1:assert d(p,1/m)<c+1e-9
        assert d(p,1/(m+1))>c-1e-9
print('A3 at one bit and 90%:',1/weight(.9,log(2)), 'before floor')
for n in range(1,13):
    pure=np.full(2**n,2.**(-n))
    for wt in (0,.25,.5,.9,1):
        rows=pure*(1-wt);rows[0]+=wt
        for D in (1,2,4,8,16):
            assert abs(sum(rows[:D])-(wt+(1-wt)*min(1,D*2.**(-n))))<1e-11
    geom=np.r_[2.**(-np.arange(1,n+1)),2.**(-n)]
    assert abs(-xlogy(geom,geom).sum()/log(2)-2*(1-2.**(-n)))<1e-12
    if n>=4:assert abs(sum(geom[:4])-15/16)<1e-12
for k in range(1,7):
    for history in range(2**k):
        assert sum(guess==history for guess in range(2**k))==1
for _ in range(64):
    D=4
    z=rng.normal(size=(16,D))+1j*rng.normal(size=(16,D))
    W=np.linalg.qr(z)[0].reshape(8,2,D)
    E=np.array([v.conj().T@v for v in W])
    best=np.linalg.eigvalsh(E)[:,-1]
    assert best.sum()<=D+1e-12
    pi=rng.dirichlet(np.ones(8))
    assert pi@best<=sum(sorted(pi,reverse=True)[:D])+1e-12
print('G1/G3 mixed and geometric atoms, G4 enumeration, G5 trace tests in 64 random quantum readers.')
for delta in (.0001,.02,.1,.5,.7,1):
    for L in (.01,.1,.8,2):
        logit=(L+h(delta))/delta
        if logit>600:continue
        beta=1/(1+exp(logit));F=L-log1p(-beta)
        assert beta<delta and abs(d(delta,beta)-F)<1e-12
        eta=beta/delta
        assert abs((1-eta)*L+h(beta)-eta*h(delta)-F)<1e-12
        for y in np.linspace(0,1,129):
            assert (1-y)*L+h(y*delta)-y*h(delta)<=F+1e-12
print('H5 binary opening optimization and H6 threshold verified, 2-bit ceiling in nats:',log(3))
# A finite analogue of H7 with a last self-loop. Tests the per-step KL bound, not the limiting law.
for delta in (.27,.75,1.):
    L=.4
    beta=1/(1+exp((L+h(delta))/delta))
    F=L-log1p(-beta)
    q=np.arange(5,65,dtype=float);r=1/(q*np.log(q)**4);r/=r.sum()
    eta=np.r_[.999,.001*r]
    b=np.log((1-beta)/(beta*eta));b[0]=(L/delta-eta[1:]@b[1:])/eta[0]
    assert min(np.diff(b))>0 and b[0]>0
    ref=np.r_[beta*eta,1-beta];row=np.r_[delta*eta,1-delta]
    K=np.zeros((len(row),len(row)))
    K[-1,-1]=K[-2,-2]=1
    for j in range(len(row)-2):
        K[j,j+1]=b[j]/b[j+1];K[j,-1]=1-K[j,j+1]
    assert abs(rel_entr(row,ref).sum()-F)<1e-12
    for i in range(80):
        row=row@K
        assert rel_entr(row,ref).sum()<=F+1e-12
        assert abs(row[:-1]@b-L)<1e-11
print('H7: 3 finite approximations, opening cost and 240 transition bounds verified.')
# I3 bounded overlap, I4 survival and truncated first moments.
for m in [3,11,43]:
    probs=rng.dirichlet(np.ones(m))
    for k in [0,1,4]:
        hits=sum(probs[np.abs(np.arange(m)-j)<=k].sum() for j in range(-k,m+k))
        assert abs(hits-(2*k+1))<1e-11
for N in (128,1024,65536):
    j=np.arange(1,N+1);s=.1/np.log(j+1000)
    masses=np.r_[1-s[0],s[:-1]-s[1:],s[-1]]
    assert abs(masses@np.arange(N+1)-s.sum())<1e-9
    assert np.max(abs(np.cumprod(np.r_[s[0],s[1:]/s[:-1]])-s))<1e-12
    print('I4 truncated days',N,'still reporting %.8f'%s[-1],'truncated expectation %.6f'%s.sum())
