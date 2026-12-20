"""Independent finite checks of the stopping-family note.
The discretized upper-bound test uses real trigonometric functions supported on a
finite frequency grid, so it checks the algebra, not infinite-time convergence.
"""
import numpy as np
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'no-terminal-change'/'deps'))
from mpmath import mp
mp.dps=65
def require(cond,msg):
    if not cond:raise ArithmeticError(msg)
# Sampled triangular matrices. Work with logs to avoid losing tiny positive entries.
for n in (1,4,9,25,100,512):
    times=np.arange(1,n+1)/n
    probes=(np.arange(n)+0.5)/n
    gaps=times[:,None]-probes[None,:]
    require(np.array_equal(gaps>0,np.tri(n,dtype=bool)),"triangular support")
    require(np.allclose(-1/np.diag(gaps),-2*n,rtol=1e-11),"diagonal logs")
print("triangular support: n=1,4,9,25,100,512. Log-diagonal evaluated without exponentiation.")
# Cross-check the complex Bessel multiplier without using the asymptotic.
for m,v in [(1,0),(2,3),(4,-7),(9,17),(25,42)]:
    s=mp.mpc(m,v)
    integral=mp.quad(lambda u:mp.exp(-s*u-1/u),[0,.1,.25,.5,1,2,4,8,16,32,64,128,mp.inf])
    formula=2*mp.besselk(1,2*mp.sqrt(s))/mp.sqrt(s)
    rel=abs(integral/formula-1)
    require(rel<mp.mpf('1e-32'),"Bessel normalization")
    print('m,xi',m,v,'relative error',mp.nstr(rel,5))
# Explicit real Pauli matrices and the imaginary one. Discrete frequency probabilities.
I=np.eye(2,dtype=complex)
X=np.array([[0,1],[1,0]],complex)
Y=np.array([[0,-1j],[1j,0]],complex)
Z=np.diag([1.,-1.])
B=[X,Y,Z]
freq=np.array([-1.,0.,1.])
hp,hm=np.maximum(freq,0.),np.maximum(-freq,0.)
coefs=np.array([[.5,0,.5],[.25j,0,-.25j],[.125,.5,.125]],complex)
Cs=np.sum(abs(coefs),axis=1)
S=np.sqrt(Cs).sum()
ws=np.sqrt(Cs)/S
cal=1.13*S**2
psi=np.concatenate([np.sqrt(abs(coefs)/(2*Cs[:,None])),
                    np.sqrt(abs(coefs)/(2*Cs[:,None]))*np.exp(1j*np.angle(coefs))],axis=1)
V=np.concatenate([np.sqrt(w)*np.kron(I,s[:,None]) for w,s in zip(ws,psi)])
h=np.tile(np.r_[hp,hm],6)
def blocks(mats):
    L=len(mats);return np.block([[mats[i] if i==j else np.zeros_like(mats[i])
                                 for j in range(L)] for i in range(L)])
M=blocks([cal*np.kron(b,np.kron(X,np.eye(len(freq)))) for b in B])
dim=len(h)
def root(a):
    ev,v=np.linalg.eigh(a)
    return (v*np.sqrt(ev))@v.conj().T
def complement(A):
    u,sv,vh=np.linalg.svd(A,full_matrices=True)
    return u[:,np.sum(sv>1.e-9):]
W=np.zeros_like(M)
J=np.zeros((4,2),complex)
envdim=dim//4
om=np.eye(envdim)[:,0]
# Tensor order: sign label, code, environment.
for i,sign in enumerate([1.,-1.]):
    P=(np.eye(dim)+sign*M/cal)/2
    L=root(V.conj().T@P@V)
    start=P@V@np.linalg.inv(L)
    rem=P-start@start.conj().T
    ev,basis=np.linalg.eigh(rem)
    inside=np.column_stack([start,basis[:,ev>0.5]])
    target=np.eye(dim)[:,i*dim//2:(i+1)*dim//2]
    wanted=target[:,[0,envdim]]
    outside=np.column_stack([wanted,np.delete(target,[0,envdim],axis=1)])
    W+=outside@inside.conj().T
    J[2*i:2*i+2,:]=L
obs=cal*np.kron(Z,I)
def err(x):return float(np.max(abs(x)))
require(err(W.conj().T@W-np.eye(dim))<2e-13,"W unitary")
require(err(W@V-np.kron(J,om[:,None]))<2e-13,"fixed program environment")
require(err(W@M@W.conj().T-np.kron(obs,np.eye(envdim)))<2e-13,"system-only output")
worst=0.
for T in np.linspace(0,1,11):
    coeff=np.array([np.sin(5*T),2*T-1,np.cos(2*T)])
    rho=(I+(S**2/cal)*sum(w*c*b for w,c,b in zip(ws,coeff,B)))/2
    require(np.linalg.eigvalsh(rho).min()>-1e-13,"density positivity")
    init=np.kron(J@rho@J.conj().T,np.outer(om,om))
    for t in np.linspace(0,3,13):
        U=(W*np.exp(-1j*t*h))@W.conj().T
        val=np.trace(U@init@U.conj().T@np.kron(obs,np.eye(envdim)))
        fs=np.array([np.cos(t),.5*np.sin(t),.5+.25*np.cos(t)])
        worst=max(worst,abs(val-coeff@fs))
require(worst<2e-12,"encoded expectation")
print('143 simulated expectations: maximum error',float(worst))
# Correlated-input loophole with fixed environment marginal.
Q=np.kron(Z,np.eye(len(freq)))
avg0=None
for T in np.linspace(0,1,11):
    coeff=[np.sin(5*T),2*T-1,np.cos(2*T)]
    joint=np.zeros((6,6),complex)
    for c,a,s in zip(Cs,coeff,psi):
        state=np.outer(s,s.conj())
        joint+=c/Cs.sum()*((1+a)*state+(1-a)*Q@state@Q)/2
    env=joint[:3,:3]+joint[3:,3:]
    if avg0 is None:avg0=env
    require(err(avg0-env)<1e-12,"same environment marginal")
    for t in np.linspace(0,3,13):
        U=np.diag(np.exp(-1j*t*np.r_[hp,hm]))
        s=U@joint@U.conj().T
        reduced=np.trace(s.reshape(2,3,2,3),axis1=1,axis2=3)
        fs=np.array([np.cos(t),.5*np.sin(t),.5+.25*np.cos(t)])
        require(err(reduced-(I+X*(coeff@fs)/Cs.sum())/2)<1.e-12,"correlated input state")
print('PASS | 143 correlated-input checks and invariant environment marginal')

