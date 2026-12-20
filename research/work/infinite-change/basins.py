"""Last-transition classification, probability bounds and independent checks."""
from fractions import Fraction as F
from pathlib import Path
from itertools import product
from math import inf, exp, log
import random,json
import numpy as np
from scipy.integrate import solve_ivp
def logarithmic(b=1,r=0):
    """Test divergence of I for beta=b log x+r log(1+log x). Use exact coefficients."""
    assert b>0 and r>=0
    return lambda d:d!=inf and (b*d<1 or (b*d==1 and r*d<=1))
def classify(E,edges,diverges):
    """E is the energy list. edges contains (i,j,saddle) without duplicates."""
    m=len(E)
    H=[[E[i] if i==j else inf for j in range(m)] for i in range(m)]
    for i,j,h in edges:
        assert i!=j and H[i][j]==inf and max(E[i],E[j])<=h<inf
        H[i][j]=H[j][i]=h
    for k,i,j in product(range(m),repeat=3):
        H[i][j]=min(H[i][j],max(H[i][k],H[k][j]))
    assert all(h<inf for row in H for h in row)
    D=[min((H[i][j]-e for j,v in enumerate(E) if v<e),default=inf) for i,e in enumerate(E)]
    out=[]
    for i,e in enumerate(E):
        if diverges(D[i]):continue
        S=tuple(j for j,h in enumerate(H[i]) if diverges(h-e))
        C=tuple(j for j in S if E[j]==e)
        if i!=min(C):continue
        active=tuple((u,v) for u,v,h in edges if u in S and diverges(h-e))
        out.append((S,C,active))
    return out
def crosscheck():
    rng=random.Random(2417)
    for n in range(1,10):
        for _ in range(80):
            E=[rng.randrange(-3,6) for i in range(n)]
            edges=[(i,j,max(E[i],E[j])+rng.randrange(4)) for i in range(n) for j in range(i+1,n) if j==i+1 or rng.random()<.48]
            D=logarithmic(F(1,rng.randrange(1,7)),F(rng.randrange(10),2))
            actual=classify(E,edges,D)
            # Direct connected components for each candidate energy, no H matrix
            expected=[]
            for i,e in enumerate(E):
                comp={i}
                for _ in E:
                    for u,v,h in edges:
                        if (u in comp or v in comp) and D(h-e):comp.update((u,v))
                if min(E[j] for j in comp)<e:continue
                c=tuple(sorted(j for j in comp if E[j]==e))
                if i==c[0]:expected.append((tuple(sorted(comp)),c,tuple((u,v) for u,v,h in edges if v in comp and D(h-e))))
            assert actual==expected
            assert len({v for s,c,a in actual for v in s})==sum(len(s) for s,c,a in actual)
    print('720 graphs independently classified.')
def psolve(rhs,y,times,method='Radau',tol=4e-12):
    a=solve_ivp(rhs,(0,times[-1]),y,method=method,rtol=tol,atol=tol/1000,t_eval=times)
    assert a.success
    assert np.min(a.y)>-1e-11 and np.max(abs(a.y.sum(axis=0)-1))<1e-9
    return a.y.T
def mixture():
    def rhs(t,p):
        x=1+t
        J=p[0]/x**3-p[1]/x**2
        K=p[1]/x-p[2]
        return [-J,J-K,K]
    T=np.unique(np.r_[np.geomspace(1,1e5,101)-1,[9,99,999,9999,99999]])
    sol=psolve(rhs,[0.,1.,0.],T)
    sol2=psolve(rhs,[0.,1.,0.],T,'BDF',1e-12)
    print('Cross-method max abs error',np.max(abs(sol-sol2)))
    assert np.max(abs(sol-sol2))<1e-9
    lo=0.;hi=1.;vals=[]
    for (A,B,C),t in zip(sol,T):
        x=1+t
        lo=max(lo,B*(1-2/x))
        hi=min(hi,1-A*(1-1/(2*x**2)))
        assert lo<hi
        if abs(log(x,10)*2-round(log(x,10)*2))<1e-8:
            vals.append([float(x),A,B,C,lo,hi])
            print('x=%9.3f  A %.9f B %.9f C %.9f   active=[%.10f, %.10f]'%(x,A,B,C,lo,hi))
    assert len(vals)==11 and hi-lo<3.1e-5
    Path(__file__).with_name('bounds.json').write_text(json.dumps(vals),'utf8')
def slow():
    for a in (.5,.8,1.3):
        alpha=.5;M=2.
        def f(t,p):
            x=1+t
            J=p[0]/x**alpha-p[1]
            K=a*(p[0]/x-p[2]/x**(1+M))
            return [-J-K,J,K]
        x=10.**np.arange(1,6)
        A,B,C=psolve(f,[1.,0.,0.],x-1).T
        print('a',a,'scaled survival',(A+B)*x**a,'scaled p_B',B*x**alpha/(A+B))
        assert abs(B[-1]*x[-1]**alpha/(A[-1]+B[-1])-1)<.005
        assert np.all(np.diff((A+B)*x**a)>0)
def verify_dissipation():
    rng=np.random.default_rng(137)
    for n in range(2,9):
        for _ in range(50):
            E=np.sort(rng.integers(-2,4,n))
            p=rng.dirichlet(np.ones(n))
            b=rng.uniform(0,4)
            h=rng.random((n,n));h=h+h.T+np.maximum.outer(E,E)
            rates=np.exp(-b*(h-E[:,None]))
            A=p[:,None]*rates;J=A-A.T
            dp=-J.sum(axis=1)
            for i in range(n-1):
                a=np.exp(-b*(E[i:]-E[i]))
                w=p[i:]/a
                g=np.sign(w[:,None]-w)@a
                assert g@dp[i:]<=-abs(J[i,i+1:]).sum()+(n-i-1)*abs(J[:i,i:]).sum()+2e-13
    print('1400 suffix inequalities checked.')
if __name__=='__main__':
    crosscheck()
    for r in (0,1,F(10001,10000)):
        assert bool(classify([0,1],[(0,1,1)],logarithmic(1,r))[0][2])==(r<=1)
    assert classify([0,1,2],[(0,1,3),(1,2,2)],logarithmic())==[((0,),(0,),()),((1,2),(1,),((1,2),))]
    assert classify([0,0,2],[(0,1,0),(1,2,2)],logarithmic())==[((0,1),(0,1),((0,1),))]
    verify_dissipation();mixture();slow()
