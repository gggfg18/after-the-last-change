"""Deterministic finite checks of loop.md. They do not replace analyticity."""
from math import pi,sqrt
import numpy as np
from numpy.linalg import qr,norm
from scipy.linalg import expm
from numpy.polynomial.legendre import leggauss

def transfer(k,L,V,r):
    I=np.eye(len(V))
    W=np.exp(1j*k*L)*V
    return (r*I+W)@np.linalg.inv(I+r*W)

def weights(r,N):
    return np.r_[r,(1-r*r)*(-r)**np.arange(N)]

def checks():
    rng=np.random.default_rng(828)
    d=4
    I=np.eye(d)
    U=qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))[0]
    H=U@np.diag([0.,.7,1.4,3.6])@U.conj().T
    V=expm(-1j*H)
    L=1.37
    a=U[:,1]+1j*U[:,3]+np.array([1.,0.,0.,.7])
    a/=norm(a)
    rho=np.outer(a,a.conj())
    for r in [.16,.41,.68]:
        s=sqrt(1-r*r)
        b=np.array([[r,s],[s,-r]])
        join=np.kron(b,I)@np.block([[I,0*I],[0*I,V]])
        assert norm(join.conj().T@join-np.eye(2*d))<1e-13
        c=weights(r,110)
        assert abs(sum(c*c)-1)<1e-13
        assert abs(sum(c*c*np.arange(len(c)))-1)<1e-13
        for N in [1,2,6]:
            assert abs(sum(c[N:]**2)-(1-r*r)*r**(2*N-2))<1e-13
        for k in [.2,1.,3.2,8.7]:
            S=transfer(k,L,V,r)
            assert norm(S.conj().T@S-I)<1e-12
            z=np.exp(1j*k*L)
            interior=np.linalg.solve(I+r*z*V,s*a)
            assert norm(join@np.r_[a,z*interior]-np.r_[S@a,interior])<1e-12
            W=I
            expansion=0.
            for w in c:
                expansion=expansion+w*W
                W=W@(z*V)
            assert norm(S-expansion)<1e-12
            eps=2e-6
            derivative=(transfer(k+eps,L,V,r)-transfer(k-eps,L,V,r))/(2*eps)
            delay=-1j*np.vdot(S@a,derivative@a)
            assert abs(delay-L*norm(interior)**2)<1e-8
        channel=0*V
        for k in .31+2*pi*np.arange(192)/(192*L):
            S=transfer(k,L,V,r)
            channel+=S@rho@S.conj().T/192
        mix=0*V
        W=I
        for w in c:
            mix+=abs(w)**2*(W@rho@W.conj().T)
            W=W@V
        assert norm(mix-channel)<1e-12
    print("G2-G5: 3 unitary joins, 12 phase delays, 3 mixed output channels passed")

    V=np.diag([1.,-1.,1j])
    O=np.ones(3)/sqrt(3)
    q=.8+.6j
    row=np.array([-(1+q)/2,(q-1)/2,1])/sqrt(2)
    Q=np.outer(row.conj(),row)
    def flip(A):
        return norm((Q@A-A@Q)@O)**2
    assert norm(Q@Q-Q)<1e-14 and norm(Q@O)<1e-14
    assert abs(flip(V)-2/15)<1e-14
    assert flip(transfer(2*pi,1.,V,.5))<1e-28
    ts,w=leggauss(36)
    values=[]
    for eps in [.1,.01,.001,.0001]:
        p=sum(w[j]*flip(transfer(2*pi+eps*t,1.,V,.5)) for j,t in enumerate(ts))/2
        assert 0<p<9*eps**2
        values.append(p)
    assert np.all(np.diff(values)<0)
    print("G6/G9: zero at one wave number vs 2/15 for one pass; 4 narrow positive packets passed")

    # Distinct length frequencies. Reconstruct low orders from a long
    # continuous interval mean using exact integrals of a truncated series.
    L1,L2=1.,sqrt(2)
    tau1,tau2=1.,sqrt(3)
    V1,V2=expm(-1j*H*tau1),expm(-1j*H*tau2)
    r1,r2=.3,.4
    n=np.arange(39)
    c1,c2=weights(r1,len(n)-1),weights(r2,len(n)-1)
    l=(n[:,None]*L1+n[None,:]*L2).ravel()
    assert len(set(l))==len(l)
    powers1=np.array([np.linalg.matrix_power(V1,int(j)) for j in n])
    powers2=np.array([np.linalg.matrix_power(V2,int(j)) for j in n])
    A=(powers2[None,:,:,:]@powers1[:,None,:,:])*(c1[:,None,None,None]*c2[None,:,None,None])
    A=A.reshape(-1,d,d)
    for k in [.8,2.4,4.9]:
        val=np.einsum('n,nij->ij',np.exp(1j*k*l),A)
        assert norm(val-transfer(k,L2,V2,r2)@transfer(k,L1,V1,r1))<1e-12
    Q=np.diag([0.,1.,0.,0.])
    alarms=(Q@A-A@Q)@a
    R=1e8
    for i,j in [(0,0),(1,0),(0,1),(1,2),(2,2)]:
        z=(l-i*L1-j*L2)*R/2
        coeff=(np.sinc(z/pi)*np.exp(1j*z))@alarms
        val=expm(-1j*(i*tau1+j*tau2)*H)
        assert norm(coeff-c1[i]*c2[j]*(Q@val-val@Q)@a)<1e-7
    assert abs(np.sinc((99-70*L2)/(2*pi)))>.99999
    # Exact coincidence for commensurate lengths 1 and 2, despite distinct actions.
    assert abs(1.*2-2.*1)<1e-15 and norm(V1@V1-V2)>1e-3
    print("G7-G8: 1521 paths, 3 double transfer values, 5 Fourier tests and close labels passed")

if __name__=='__main__':
    checks()
