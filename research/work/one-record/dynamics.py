"""Small independent checks. Energies are in hbar=1 units."""
import itertools as it
from math import pi,ceil,log2
import numpy as np
from scipy.linalg import eigh_tridiagonal
from scipy.special import jv, comb
from scipy.stats import binom

def near(a,b,tol=4e-11):
    delta=float(np.max(np.abs(np.asarray(a)-np.asarray(b))))
    assert delta<tol,delta
    return delta

def copy_bit(b,y):
    if b==2:return y
    return b if y==2 else 2 if y==b else y

def history(L=12):
    n=L//2
    regs=list(it.product(range(2),range(3),range(3)))
    N=len(regs)*L
    def W(j,b,m,d):
        if j>=n:m=copy_bit(b,m)
        if j>n:d=copy_bit(m,d)
        return (b,m,d)
    def position(j,reg):return j*len(regs)+regs.index(reg)
    def loc(j,r):return position(j,W(j,*r))
    h=np.arange(L); F=np.exp(2j*pi*h[:,None]*h/L)/np.sqrt(L)
    shift=np.zeros((N,N))
    basis=np.zeros((N,N),complex)
    for i,r in enumerate(regs):
        ix=[loc(j,r) for j in h]
        shift[np.roll(ix,-1),ix]=1.
        basis[np.ix_(ix,np.arange(i*L,(i+1)*L))]=F
    near(shift@shift.T,np.eye(N))
    near(np.linalg.matrix_power(shift,L),np.eye(N))
    for r in regs:
        b,m,d=r
        got=shift[:,position(n,r)].argmax()
        assert got==position(n+1,(b,m,copy_bit(m,d)))
    w=2*pi/L
    E=np.tile(h*w,len(regs))
    HR=(basis*E)@basis.conj().T
    near(HR,HR.conj().T)
    near((basis*np.exp(-1j*E))@basis.conj().T,shift)
    checks=[]
    for b in range(2):
        r=(b,2,2); start=regs.index(r)*L
        # coefficients indexed by clock energy, physical R coordinate
        Psi=basis[:,start:start+L][:,::-1].T/np.sqrt(L)
        residual=near((h*w)[:,None]*Psi+Psi@HR.T,(L-1)*w*Psi)
        C=F.conj()
        projected=C.conj().T@Psi
        desired=np.zeros_like(shift[:L])
        for j in h:desired[j,loc(j,r)]=1/L
        err=near(abs(projected)**2,desired)
        # trace over program mode in the physical field embedding
        labelProb=abs(projected@basis.conj())**2
        labelProb=labelProb.reshape(L,len(regs),L).sum(axis=-1)*L
        near(labelProb,np.tile(np.eye(len(regs))[regs.index(r)],(L,1)))
        checks.append([residual,err])
    # Fourier-moment argument and lower bound with noise
    for size in range(2,82,2):
        t=np.arange(size-1)
        a=(-1.)**t*np.sin((t+1)*pi/size)
        near(np.dot(a[:-1],a[1:])/np.dot(a,a),-np.cos(pi/size))
        for m in range(1,size//2+1):
            tri=np.maximum(0.,1-np.minimum(np.arange(size),size-np.arange(size))/m)
            coef=np.fft.fft(tri)/size
            near(coef[0],m/size);near(coef.sum(),1)
            assert np.min(coef.real)>-1e-12
    err=.01
    ent=-err*log2(err)-(1-err)*log2(1-err)
    assert ceil(2**(10*(1-ent)))==585
    return dict(states=N,energy=(L-1)*w,checks=checks,phase_minimum=585,
                all_gate_inputs=len(regs),moments_tested_through_L=80)

def finite_chain():
    # Exact reachable subspace of the actual sparse register Hamiltonian.
    def action(j,s):
        z=list(s)
        if not (cut and j==3):z[j]=copy_bit(z[j-1],z[j])
        return tuple(z)
    n=9;g=np.sqrt(np.arange(1,n+1)*np.arange(n,0,-1))/2
    vals,V=eigh_tridiagonal(np.full(n+1,n/2),g)
    near(vals,np.arange(n+1))
    maxerr=0.
    for b,cut in it.product([0,1],[False,True]):
        regs=[(b,)+(2,)*n]
        for j in range(1,n+1):
            regs.append(action(j,regs[-1]))
            assert action(j,regs[-1])==regs[-2]
        passed=(np.array(regs)==b).astype(float)
        for z in np.linspace(0,2,81):
            p=np.sin(z*pi/2)**2
            psi=V@(np.exp(-1j*vals*z*pi)*V[0])
            actual=abs(psi)**2
            ref=binom.pmf(np.arange(n+1),n,p)
            maxerr=max(maxerr,near(actual,ref))
            expect=binom.sf(np.arange(n+1)-1,n,p)
            if cut:expect[3:]=0.
            near(actual@passed,expect)
            if abs(z-1)<1e-12:
                assert (actual@passed)[5]<(1e-10) if cut else (actual@passed)[5]>1-1e-10
            vel=abs(2*np.sum(g*(psi[1:].conj()*psi[:-1]).imag))
            assert vel<=2*g.max()+1e-10
    return dict(source_branches=2,link_settings=2,times_per_setting=81,
                max_binomial_error=maxerr,midpoint_on=1,midpoint_gate3_disabled=0)

def half_line():
    # Verified against a long finite truncation at times before the return.
    N=200; k=4
    E,V=eigh_tridiagonal(np.full(N,2.),np.ones(N-1))
    def evolve(t,v):return V@(np.exp(-1j*t*E)*(V.T@v))
    e0=np.eye(N)[0]
    times=np.linspace(9,53,23)
    prob_sum=0.;v=e0;dev=0.;last=0.
    for t in times:
        j=np.arange(128)
        amp=np.exp(-2j*t)*(-1j)**j*(jv(j,2*t)+jv(j+2,2*t))
        near(amp,np.exp(-2j*t)*(-1j)**j*(j+1)*jv(j+1,2*t)/t)
        u=evolve(t,e0)
        dev=max(dev,near(amp,u[:len(amp)]))
        prob_sum+=np.linalg.norm(u[:k])**2
        v=evolve(t-last,v);v[:k]=0;last=t
        bad=1-np.linalg.norm(v)**2
        assert 0<bad<=4*prob_sum+1e-11
    return dict(first_time=times[0],last_time=times[-1],checks=len(times),
                worst_amplitude_difference=dev,sequential_failure=bad,
                union_bound=4*prob_sum,truncation=N)
if __name__=='__main__':print(history(),finite_chain(),half_line())
