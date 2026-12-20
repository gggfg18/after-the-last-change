"""Check G/H directly, including departure, smoothing, and the limiting history."""
import math as m
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp,quad
from scipy.linalg import expm
def at(L):return L-.5*m.log1p(.25*L**4)
def par(x):
    L=brentq(lambda y:at(y)-x,5,x+100)
    return 2/L**2,L*L-2*L+4/L**2
def chi(q):
    if q<=1:return 1.
    if q>=2:return 0.
    a=m.exp(-1/(2-q));b=m.exp(-1/(q-1))
    return a/(a+b)
def g(y):
    if y<=0 or y>=m.exp(-6):return 0.
    return y*m.log(y)**2*chi(y*m.exp(7))
def psi(y):return m.exp(-1/y) if y>0 else 0.
def smooth(target,z,ep):
    q=chi(abs(z)/ep*2)
    B=chi(abs(target)/ep)*g(target)
    return (1-q)*g(z)+q*B
def f(x,y):
    w,h=par(x)
    t=w+y
    A=1+t*t+t*w+w*w-2*(t+w)*(2+t*t+w*w)/h
    C=2*(1+t*t)**2/h
    return A,C
def surf(t,y):
    u=y[0];v=psi(u);a,c=f(t,v)
    return [a*u*u+c]
def cross(t,y):return y[0]-.125
cross.terminal=True
def growth(t,y):
    v=y[0];a,c=f(t,v)
    return [a*v+c*g(v)]
def limit(t,y):return par(t)[0]+y[0]-2
limit.terminal=True
for L in (16,20,25,40,55,64):
    x=at(L)
    u=solve_ivp(surf,[x,x+15*L],[0.],rtol=1e-10,atol=1e-13,events=cross,max_step=.1)
    assert u.status==1
    v=solve_ivp(growth,[u.t[-1],u.t[-1]+20],[m.exp(-8)],rtol=1e-11,atol=1e-14,events=limit,max_step=.02)
    assert v.status==1 and abs(limit(v.t[-1],v.y[:,-1]))<1e-11
    values=np.concatenate(([psi(y) for y in u.y[0]],v.y[0]))
    assert np.all(np.diff(values)>=-1e-14)
    for eps in (1.e-4,1.e-6,1.e-8):
        for target in values:
            assert abs(smooth(target,target,eps)-g(target))<1e-14
            for k in (0.,.25,.7,1.5,3.):
                z=k*eps
                assert abs(smooth(target,z,eps)-g(z))<=3*eps*m.log(1/eps)**2
    left=1.5*m.exp(-2*x)
    assert abs(left-1.5*m.exp(-2*L)*(1+L**4/4))<left*1e-13
    print('ell',L,'b',round(x,7),'log inverse radius at entry to slow cone',round(v.t[-1],8),'remaining heat',left)
for t in np.linspace(0,8,45):
    V=lambda u:m.pi*u**2+.5*m.pi*(m.cos(2*u)-1) if u<=m.pi else 2*m.pi**2*u-m.pi**3
    ball=lambda u:2*m.pi*u-m.pi*m.sin(2*u) if u<=m.pi else 2*m.pi**2
    assert abs(V(t)-quad(ball,0,t,points=[m.pi] if t>m.pi else [])[0])<1e-10
A=np.array([[0.,2.,-1.],[-2.,0.,0.],[1.,0.,-1.]])
for t in np.linspace(-.5,.5,121):
    v=np.array([0.,0.,1.]);w=v.copy()
    for i in range(1,25):
        w=A@w*t/i
        v+=w
    assert np.linalg.norm(v-expm(A*t)[:,2])<5e-15
print('Causal volumes and 121 stored-current chart samples passed.')
