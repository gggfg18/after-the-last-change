"""Checks of two-species normal ordering, stress parity and ordered thermal kernels."""
import numpy as np
import math
from scipy.special import eval_chebyu
V=2*math.pi**2
for N in [1,3,5,7,9]:
    d=N+2;ann=np.diag(np.sqrt(np.arange(1,d)),1)
    R=(ann+ann.T)/np.sqrt(2*V)
    s=np.linalg.matrix_power(R,N)
    p=1/(4*N);v0=np.zeros(d*d);v0[0]=1
    v1=np.zeros_like(v0);v1[N*d+N]=1
    q=np.kron(s,s)
    assert abs(v0@q@v1-math.factorial(N)/(2*V)**N)<1e-14
    even=np.kron(R@R+np.eye(d),np.eye(d))+np.kron(np.eye(d),R@R)
    pi=np.kron(np.diag((-1.)**np.arange(d)),np.eye(d))
    assert np.allclose(pi@even,even@pi) and v0@even@v1==0
    for t in np.linspace(0,2*np.pi,16):
        z=np.sqrt(1-p)*v0+np.sqrt(p)*np.exp(-2j*N*t)*v1
        val=np.vdot(z,q@z)-((1-p)*(v0@q@v0)+p*v1@q@v1)
        ref=2*np.sqrt(p*(1-p))*math.factorial(N)/(2*V)**N*np.cos(2*N*t)
        assert abs(val-ref)<2e-14
def K(u,x,b):
    return 1/(8*math.pi**2*(np.cos(u)-x))+sum(np.cos(n*u)*eval_chebyu(n-1,x)/np.expm1(n*b) for n in range(1,150))/V
errs=[]
for theta in [.01,.04,.2,.7,1.3]:
    x=np.cos(theta)
    for t in [.3,.6,1.7,2.5,3.7,5.8]:
        for b in [.6,1.,2.6,4.]:
            # Alternative sum by geometric series in the thermal occupation.
            q=1/(8*math.pi**2*(np.cos(t)-x))
            for j in range(1,72):
                z=np.exp(-j*b+1j*t)
                q+=np.real(z/(1-2*x*z+z*z))/V
            errs.append(abs(K(t,x,b)-q))
            assert abs(K(t,x,b)-K(2*math.pi-t,x,b))<5e-13
assert max(errs)<2e-14
print('80 parity and joint checks, 120 kernel checks, maximum residual',max(errs))
from scipy.integrate import quad
def weights(n,R=.4):
    def s(j):return R if j==0 else math.sin(j*R)/j
    I=(s(n-2)-s(n+2))/4-math.cos(R)*(s(n-1)-s(n+1))/2
    if n<=120:
        c=quad(lambda x: math.sin(x)*(math.cos(x)-math.cos(R))*math.sin(n*x),0,R)[0]
        assert abs(c-I)<2e-16
    return I*I/(n*math.tanh(2.2482677256019*n/2))
W=np.array([weights(n+1) for n in range(12000)])
short=W[:120]/np.sum(W[:120]); long=W/np.sum(W)
def k(t,w):return np.dot(w,np.cos(t*2*np.pi*np.arange(1,len(w)+1)))
err=max(abs(k(t/100,long)-k(t/100,short)) for t in range(101))
assert err<1e-4
print('Thermal patch. 120 vs 12000 frequency shells, maximum slider difference',err)
for t in [0,.1,.25,.5,1]:print(t,format(k(t,short),'.4f'))
