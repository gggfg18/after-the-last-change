"""Checks for E1-E11, including directed scattering and the slit-plane construction.
Uses compact numerical samples, not a proof of the analytic uniqueness theorem.
"""
from itertools import product
import numpy as np
from numpy import pi
from numpy.linalg import norm
from scipy.integrate import quad

m,g=1.25,.8
eye=np.eye
I=eye(4,dtype=complex)
pauli=[np.array([[0,1],[1,0]]),np.array([[0,-1j],[1j,0]]),np.diag([1,-1])]
menu=[np.kron((eye(2)+s)/2,eye(2)) for s in pauli]
w=np.array([.17,.29,.54])
start=np.array([1.,0.,0.])
a=(start-np.sqrt(w))/norm(start-np.sqrt(w))
prep=eye(3)-2*np.outer(a,a)
omega=np.array([.3,.1j,-.6j,.7])
omega=omega/norm(omega)
H=1.8*I+sum(t*np.kron(pauli[i],pauli[(i+1)%3]) for i,t in enumerate([.17,.53,.71]))
H+=.16*np.kron(pauli[1],eye(2))
D,U=np.linalg.eigh(H)
assert D.min()>0 and np.min(np.diff(D))>.01


def solve_jump(k, H):
    """Unknowns f_reflected, f_transmitted for simultaneous incident columns."""
    d=H.shape[0]
    mat=np.block([[-eye(d),eye(d)],
                  [1j*k*eye(d),1j*k*eye(d)-2*m*g*H]])
    sol=np.linalg.solve(mat,np.vstack((eye(d),1j*k*eye(d))))
    return sol[:d],sol[d:]


def first(st):
    out=np.zeros_like(st)
    for j,P in enumerate(menu):
        for bit in (0,1):
            out[j,bit]=st[j,bit]@(I-P).T+st[j,1-bit]@P.T
    return out


def second(st):
    out=np.zeros_like(st)
    for j,P in enumerate(menu):
        for b1,b2,arrival,flag in product(range(2),repeat=4):
            row=out[j,b1,b2,1-arrival,flag^b1^b2]
            row+=(I-P)@st[j,b1,b2,arrival,flag]
            row+=P@st[j,b1,1-b2,arrival,flag]
    return out


def one(k):
    R,T=solve_jump(k,H)
    assert norm(T-np.linalg.inv(I+1j*m*g*H/k))<2e-14
    assert norm(T.conj().T@T+R.conj().T@R-I)<2e-14
    assert norm(T.conj().T@R+R.conj().T@T)<2e-14
    # program, first result, second result, arrival, alarm, object-environment
    initial=np.zeros((3,2,2,2,2,4),complex)
    initial[0,0,0,0,0]=omega
    enter=first(np.tensordot(prep,initial,axes=(1,0)))
    reflected=np.tensordot(prep.conj().T,first(enter@R.T),axes=(1,0))
    out=second(enter@T.T)
    alarm=norm(out[:,:,:,1,1])**2
    arrived=norm(out[:,:,:,1,:])**2
    assert norm(reflected[:,:,:,1,:])+norm(reflected[:,:,:,:,1])==0
    assert abs(norm(reflected)**2+arrived-1)<3e-14
    assert abs(alarm-sum(c*norm((P@T-T@P)@omega)**2 for c,P in zip(w,menu)))<3e-14
    assert abs(arrived-sum(c*(norm(T@P@omega)**2+norm(T@(I-P)@omega)**2)
                            for c,P in zip(w,menu)))<3e-14
    return alarm,arrived


def check_records():
    for k in np.geomspace(.03,9.,24):
        F,p=one(k)
        assert 0<F<p<1
    # Finite-spectrum version of E5, recover all commutator-vector residues.
    k=np.array([.07,.4,2.,10.])
    coeff=1/(1+1j*m*g*D[None,:]/k[:,None])
    for P in menu:
        data=[]
        for t in k:
            T=solve_jump(t,H)[1]
            data.append((P@T-T@P)@omega)
        recovered=np.linalg.solve(coeff,np.array(data))
        for u,row in zip(U.T,recovered):
            B=np.outer(u,u.conj())
            assert norm(row-(P@B-B@P)@omega)<1e-10
    hidden=np.kron(eye(2),np.array([[1.,.21j],[-.21j,1.7]]))
    for P in menu:
        T=solve_jump(1.2,hidden)[1]
        assert norm(P@T-T@P)<1e-15
    print("E1-E3/E5 24 full gate and flux checks, 12 spectral residues and a hidden environment")


def packet():
    # Fourier wave synthesis on both half-lines. Normalize in incoming wave number.
    n=16384
    dk=12/n
    k=np.arange(n)*dk
    dx=2*pi/(n*dk)
    x=np.fft.fftfreq(n,d=1/(n*dx))
    f=np.zeros(n)
    band=(k>1)&(k<3)
    f[band]=np.exp(-1/(1-(k[band]-2)**2))
    f/=np.sqrt(np.sum(abs(f)**2)*dk)
    energy=k*k/(2*m)
    c=m*g*1.16
    t=k/(k+1j*c)
    r=t-1
    def sq(z):return np.sum(abs(z)**2)*dx
    for time in (-160.,0.,160.):
        inc=f*np.exp(-1j*energy*time)*dk/np.sqrt(2*pi)
        forward=lambda v:np.fft.ifft(v)*n
        incoming=forward(inc)
        returned=np.fft.fft(inc*r)
        through=forward(inc*t)
        exact=np.where(x<0,incoming+returned,through)
        leftgrad=forward(1j*k*inc)+np.fft.fft(-1j*k*inc*r)
        rightgrad=forward(1j*k*inc*t)
        assert abs(leftgrad[0]+2*c*exact[0]-rightgrad[0])<3e-13
        assert abs(incoming[0]+returned[0]-through[0])<2e-14
        if time!=0:
            target=incoming if time<0 else returned+through
            assert sq(exact-target)<1e-10
            assert abs(sq(exact)-1)<2e-8
    totals=abs(f*r)**2+abs(f*t)**2
    assert abs(np.dot(energy,totals-abs(f)**2)*dk)<1e-13
    print("E4 one normalizable packet, past and future tails, value and derivative boundary, energy")


def scalar():
    for x in [.01,.2,1.,2.,4.]:
        f=lambda u:np.exp(-u-1j*x*u)
        t=quad(lambda u:f(u).real,0.,55.,epsabs=1e-12)[0]+1j*quad(
            lambda u:f(u).imag,0.,55.,epsabs=1e-12)[0]
        p=quad(lambda u:np.exp(-u)*np.sin(x*u/2)**2,0.,55.,
               epsabs=1e-12,epsrel=1e-12)[0]
        assert abs(t-1/(1+1j*x))<1e-11
        assert abs(abs(1-t)**2/4-x*x/(4*(1+x*x)))<1e-11
        assert abs((1+abs(t)**2)/2-(2+x*x)/(2*(1+x*x)))<1e-11
        assert abs(p-abs(1-t)**2/2)<1e-11
    # E7: m0 sampled wave numbers fully blind, a further one sees the swap.
    for m0 in (1,2,4,6):
        vals=np.geomspace(.02,40,m0+2)
        ks=np.sqrt(vals[:-2]*vals[1:-1])
        psi=np.ones(len(vals))/np.sqrt(len(vals))
        cols=np.stack([psi]+[psi/(1+1j*vals/k) for k in ks],axis=1)
        assert np.linalg.matrix_rank(cols)==m0+1
        v=np.linalg.svd(cols,full_matrices=True)[0][:,-1]
        assert norm(v.conj()@cols)<2e-14
        Q=np.outer(v,v.conj())
        J=eye(len(vals))
        G=np.kron(eye(2),J-Q)+np.kron(pauli[0],Q)
        full=G@np.kron(eye(2),np.diag(vals))@G.conj().T
        for k in ks:
            R,T=solve_jump(k,full)
            for q in [np.array([1,0]),np.array([.6j,.8])]:
                state=np.kron(q,psi)
                assert norm(T@state-np.kron(q,psi/(1+1j*vals/k)))<3e-12
                assert norm(R@state-(T@state-state))<3e-12
        assert abs(np.vdot(v,psi/(1+1j*vals/44)))>1e-5
        assert abs(np.vdot(v,psi*np.exp(-1j*vals*.615)))>1e-4
    print("E6-E7 coherent versus mixed, four finite-shell null-space examples")


def reservoir():
    # E8: use energy-shell amplitude before absorbing sqrt(m/k), then normalize.
    nodes,weights=np.polynomial.legendre.leggauss(64)
    E=3.3
    lo,hi=.5,2.9
    def amp(r):return (1.+.5*r)*np.exp(1j*r)
    def avg(k,r,wt):
        v=np.array([one(t) for t in k])
        return np.r_[np.sum(wt*abs(amp(r))**2), (wt*abs(amp(r))**2)@v]
    r=(lo+hi)/2+(hi-lo)*nodes/2
    k=np.sqrt(2*m*(E-r))
    by_r=avg(k,r,weights*(hi-lo)/2*m/k)
    a,b=np.sqrt(2*m*(E-np.array([hi,lo])))
    k=(a+b)/2+(b-a)*nodes/2
    by_k=avg(k,E-k*k/(2*m),weights*(b-a)/2)
    assert norm(by_r-by_k)<3e-12
    _,alarm,arrival=by_r/by_r[0]
    assert 0<alarm<arrival<1
    # E9: the opaque offset attenuates transmission, free phase unchanged.
    gap=1.5
    for k in (.6,1.,2.):
        last=np.ones(2)
        for L in (1.,10.,100.,1000.,10000.):
            amp0,amp1=1/(1+1j*(L+np.array([0.,gap]))/k)
            this=np.array([abs(amp0-amp1)**2/4,(abs(amp0)**2+abs(amp1)**2)/2])
            assert np.all(this<last)
            assert abs(np.sin(((L+gap)-L)*pi/(2*gap))**2-1)<1e-14
            last=this
        assert max(last)<5e-8 and last[0]<1e-14
    print("E8-E9 fixed total energy, reservoir change of variables, 15 opaque offsets")


def slit():
    # E10-E11: approximate the infinite product for q_n=4^-n.
    # The finite prefixes test the Cauchy representation, not convergence of the series.
    q=4.**(-np.arange(1,28))
    w=np.sqrt(-1j*q)
    roots=(w-1)/(w+1)
    assert np.all(np.abs(roots)<1)
    def kernel(z):
        b=np.ones_like(z,dtype=complex)
        xi=(z-1)/(z+1)
        for a in roots:
            b*=(np.conj(a)/abs(a))*(a-xi)/(1-np.conj(a)*xi)
        return b*np.exp(-np.sqrt(z)-1/np.sqrt(z))
    x=np.linspace(-24.,24.,8001)
    u=np.exp(x)
    masses=(kernel(-1j*np.sqrt(u))-kernel(1j*np.sqrt(u)))*u*(x[1]-x[0])/(2j*pi)
    assert abs(masses.sum())<1e-10
    for k in np.r_[q[:6],.13,.9,2.]:
        value=np.sum(masses/(u-1j*k))
        assert abs(value-kernel(np.sqrt(-1j*k)))<1e-10
        if k in q[:6]:assert abs(value)<1e-10
        else:assert abs(value)>1e-5
    for power in (2,3):
        v=np.arange(1,5001,dtype=float)**(-power)
        w=np.sqrt(-1j*v)
        z=(w-1)/(w+1)
        ratio=(1-abs(z))*(1+v)/np.sqrt(v)
        assert np.all((ratio>.5)&(ratio<3.))
    print("E10-E11 normalized factors, 27-factor slit integral, 6 zeros and 3 nonzeros")


if __name__=="__main__":
    check_records()
    packet()
    scalar()
    reservoir()
    slit()
