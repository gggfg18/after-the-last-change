"""Checks for F1-F6. Interval statements in the manuscript use analytic arguments."""
import numpy as np
from fractions import Fraction as Q
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from math import exp, factorial, log
# F4: coefficient triangle of -x y y' for n=1,...,10.
N=10
a=[[Q(1)]]
for j in range(N):
    up=[Q(0)]*(j+2)
    for l,r in enumerate(a[-1]):
        up[l]+=-r*j*j/(j+1)
        up[l+1]+=-r/(j+1)
    a.append(up)
for j in range(1,N+1):
    p=[Q(0)]*(j+1)
    for i in range(j+1):
        for u,x in enumerate(a[i]):
            for v,y in enumerate(a[j-i]):
                p[u+v]+=-j*x*y/2
    assert not p[0] and p[-1]==Q(-j*(-2)**j,2*factorial(j))
print('F4 exact coefficient audit through 10')
L=11.;lams=np.array([.75,1.6,2.45])
def cut(u):
    if u<=0:return 0.,0.
    a=exp(1-1/u)
    return a,a/(u*u)
def M(t,n):
    return L*exp(t)/(1-cut(t-n)[0])
for u in np.linspace(-.1,.999999,2001):
    f,fp=cut(u)
    assert 0<(1-f+fp)/(L*exp(u+.1))<1
# F3: check regular finite and infinite branches by solving Riccati equation backwards.
def bridge(t):
    if t<=.02 or t>=.46:return np.zeros(3)
    y=(t-.02)/.44
    return exp(-.03/y-.03/(1-y))*np.array([1.,y,y*y])
def back(n,p=None):
    if p is None:p=np.zeros(3)
    def rhs(t,r):
        m=M(t,n)+np.dot(bridge(t),p)
        return m*r-lams-r*r
    end=4.4 if n>4 else n+1-.0005
    ans=solve_ivp(rhs,[end,0.],np.zeros(3),method='Radau',dense_output=True,rtol=3e-12,atol=5e-15)
    assert ans.success
    return ans.sol
ref=back(10)
nodes,w=np.polynomial.legendre.leggauss(120)
def integ(f,a,b):
    return np.sum(np.stack([f(a+(b-a)*(1+x)/2)*t for x,t in zip(nodes,w)]),axis=0)*(b-a)/2
for n in [10,1,2]:
    sol=back(n)
    end=4.35 if n>4 else n+.999
    for t in np.linspace(0,end,99):
        assert (sol(t)>0).all() and (sol(t)<2*lams/M(t,n)).all()
    acc=integ(sol,0,end)
    assert (np.exp(acc)<2).all()
    print('F3',n,'initial slopes',sol(0.),'sampled late values',np.exp(acc))
# F4: differentiate the backwards problem with respect to internal pulses and
# compare with the Green formula. Use a different pulse basis to test the rank.
def kernel(t):
    logz=integ(ref,0,t)
    return -exp(-L*(exp(t)-1))*np.outer(np.exp(2*logz)*ref(t),bridge(t))
J=integ(kernel,.02,.46)
assert abs(np.linalg.det(J))>1e-20
for i in (0,1,2):
    delta=np.eye(3)[i]*.0005
    numerical=(back(10,delta)(0)-back(10,-delta)(0))/.001
    assert max(abs(numerical-J[:,i]))<1e-8
print('F4 kernel check singular values',np.linalg.svd(J,compute_uv=False))
# F6: remove rapidly growing amplitude G by evolving U=G/G', V=z/G, W=z'/G'.
# U'=1-MU, V'=(W-V)/U, W'=-lambda U V
def forward(n):
    def f(t,data):
        U=data[0];V=data[1:4];W=data[4:7]
        return np.r_[1-M(t,n)*U,(W-V)/U,-lams*U*V,1/U]
    a=1.e-7
    final=solve_ivp(f,[a,5.05 if n>4 else n+.995],np.r_[a-L*a*a/2,1-lams*a*a/6,1-lams*a*a/2,log(a)+L*a/2],method='Radau',rtol=2.e-10,atol=1.e-12,dense_output=True)
    assert final.success
    return final
n=1.;ini=forward(10);fin=forward(n)
gap=0
for t in np.linspace(n+.01,n+.99,100):
    out=fin.sol(t)
    h=brentq(lambda x:ini.sol(x)[-1]-out[-1],.99,5.05)
    gap=max(gap,max(abs(ini.sol(h)[1:4]/out[1:4]-1)))
    assert min(out[1:4])>1-max(lams)/L
bound=max(lams)*(1+1/L)*exp(-n)/(L-max(lams))
assert 0<gap<bound
print('F6 same G, relative difference, bound',gap,bound)
