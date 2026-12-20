"""Discrete verification of the signed readout and echo.
A finite Fourier grid always repeats; the continuum proof is required for the infinite future.
"""
import numpy as np
N=2**15
period=8.0
t=np.arange(N)*period/N
t[t>=period/2]-=period
omega=2*np.pi*np.fft.fftfreq(N,period/N)
def B(x,p):
    y=np.zeros_like(x)
    positive=x>0
    y[positive]=np.exp(-1/x[positive]**p)
    return y
X=np.array([[0,1],[1,0]])
def check(b,message):
    if not b: raise ValueError(message)
for p,m,c in [(1,0,1),(2,3,2)]:
    u=-t
    chi=B(2-u,p)/(B(2-u,p)+B(u-1,p))
    g=c*B(u,p)*chi
    mask=u>0
    g[mask]/=u[mask]**m
    y=np.fft.fft(g)/N
    C=np.sum(abs(y))
    w=abs(y)/C
    psi=np.sqrt(w/2)*np.stack([np.ones_like(y),np.exp(1j*np.angle(y))])
    H=np.stack([np.maximum(omega,0),np.maximum(-omega,0)])
    def evolve(psi,t):
        return np.exp(-1j*t*H)*psi
    def reduced(psi):
        return psi@psi.conj().T
    check(abs(np.sum(abs(psi)**2)-1)<1.e-13,"norm")
    err=0.
    for offset in (-1.875,-1.,-.875,-.5,-.25,-.125,0.,.125,.5,1.,2.,3.5):
        expected=(np.eye(2)+g[round(offset*N/period)%N]*X/C)/2
        err=max(err,float(np.max(abs(reduced(evolve(psi,offset))-expected))))
    check(err<1.e-12,"partial trace")
    print("p =",p,"| C =",round(float(C),8),"| maximum sampled error",err)
    initial=evolve(psi,-1.)
    for time in [.25,.75,1.125]:
        duration=time+1.
        before=evolve(initial,duration)
        swapped=before[::-1]
        echo=evolve(swapped,duration)
        passive=evolve(before,duration)
        e1=np.max(abs(reduced(echo)-reduced(initial)))
        e2=np.max(abs(reduced(swapped)-np.eye(2)/2))
        e3=np.max(abs(reduced(passive)-np.eye(2)/2))
        check(max(e1,e2,e3)<1.e-12,"echo recovery")
        print("  swap",time,"recovery",time+duration,"max error",max(e1,e2,e3))
    # Continuous-time exact algebra for one energy at a time is in the paper.
    # The next step exhibits the unavoidable recurrence of this discrete approximation.
    check(np.max(abs(reduced(evolve(initial,period))-reduced(initial)))<1.e-11,"grid recurrence")
print("PASS: finite-grid partial traces, pulse, no pulse, recurrence. No infinite-time extrapolation.")

