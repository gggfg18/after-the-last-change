"""D: Finite checks of a time-independent positive dilation and its observations.

The smooth profile is quadratured. Exact vanishing and the energy lower
bound follow from the analytical arguments, not from rounded zeros here.
"""
import math
import numpy as np
from scipy.integrate import quad
from scipy.special import roots_legendre

pi=math.pi
rng=np.random.default_rng(81953)


def bump(x):
    if 0. < x < 1.:
        return math.exp(4.-1./(x*(1.-x)))
    return 0.


def fourier():
    # The T=1 dimensionless profile. Integrate |F|^2 exp(-it w)
    # against a nonnegative, explicitly truncated frequency distribution.
    norm=quad(lambda x:bump(x)**2,0,1,epsabs=1e-14,epsrel=1e-12)[0]
    z,dz=roots_legendre(440)
    x=.5*(z+1.)
    coeff=np.exp(4.-1./(x*(1.-x)))*dz/(2.*math.sqrt(norm*2.*pi))
    dw=.125
    w=np.arange(-3840,3841)*dw
    g=np.concatenate([np.exp(-1j*np.outer(b,x))@coeff for b in np.array_split(w,16)])
    p=np.abs(g)**2*dw
    assert abs(p.sum()-1.)<1e-10
    T=1.72
    w=w/T
    energy0=np.maximum(0.,w)
    energy1=np.maximum(0.,-w)
    assert np.array_equal(energy0-energy1,w)
    assert abs(p@(energy0-energy1))<1e-10
    assert min(p@energy0,p@energy1)>0
    err=0.
    for u in [0.,.012,.11,.29,.5,.7,.86,.999,1.,1.003,1.23,2.1,6.5]:
        ov=quad(lambda x:bump(x)*bump(x+u),0,max(1.-u,0.),epsabs=1e-14)[0]/norm
        observed=np.dot(p,np.exp(1j*T*u*(energy1-energy0)))
        err=max(err,abs(observed-ov))
    assert err<1e-10
    print('D2 profile, 13 shifts within 1e-10. Dimensionless mean energy %.6f'%(T*(p@energy0)))


def choi(ops):
    d=ops[0].shape[0]
    return sum(np.outer(a.flatten(),a.conj().flatten()) for a in ops)/d


def identity_part(J):
    d=round(math.sqrt(J.shape[0]))
    om=np.eye(d).flatten()/math.sqrt(d)
    val,vec=np.linalg.eigh(J)
    w=abs(vec.conj().T@om)**2
    mask=val>1e-10
    if w[~mask].sum()>1e-10:return 0.
    return 1./np.sum(w[mask]/val[mask])


def verify_dilation():
    # Independently construct D3 and act on one half of a maximally
    # entangled input. Checking only one uncorrelated density matrix would
    # miss the off-diagonal channel elements.
    tests=0
    for d in [2,3,4]:
        for k in [1,2,3,4]:
            m=2**k
            I=np.eye(d)
            rank=3
            q,_=np.linalg.qr(rng.normal(size=(rank*d,d))+1j*rng.normal(size=(rank*d,d)))
            K=q.reshape(rank,d,d)
            target=choi([I])/m+(1-1/m)*choi(K)
            assert identity_part(target)>=1/m-1e-9
            aux=1+(m-1)*rank
            W=np.zeros((m,aux,d,d),complex)
            W[0,0]=I
            for j in range(1,m):
                W[j,1+(j-1)*rank:1+j*rank]=K
            V=np.fft.ifft(W,axis=0,norm='ortho')
            iso=V.transpose(1,2,0,3).reshape(aux*d,m*d)
            assert np.max(abs(iso.conj().T@iso-np.eye(m*d)))<1e-12
            assert np.max(abs(V.sum(axis=0)/math.sqrt(m)-W[0]))<1e-12
            # Dispersion of static frequencies over the full Hamiltonian.
            bits=(np.arange(m)[:,None]>>np.arange(k))&1
            w=rng.normal(size=k)
            ene=np.where(bits==0,np.maximum(w,0.),np.maximum(-w,0.)).sum(axis=1)
            assert min(ene)>=0
            acted=(V.reshape(m,-1).T@ene).reshape(aux*d,d)/math.sqrt(m)
            assert np.max(abs(W[0].reshape(aux*d,d).conj().T@acted-I*np.abs(w).sum()/2))<1.e-11
            distances=(bits[:,None,:]!=bits[None,:,:]).sum(axis=-1)
            X=V.reshape(m,aux,d*d)
            for c in [0.,.002,.187,.55,.921,1.]:
                J=np.einsum('iar,ij,jas->rs',X,c**distances,X.conj(),optimize=True)/(m*d)
                r=((1+c)/2)**k
                assert np.max(abs(J-(r*choi([I])+(1-r)*choi(K))))<1e-11
                if c==0: assert np.max(abs(J-target))<1e-11
                tests+=1
    print('D1-D3 full Choi evolutions checked:',tests)


def reset():
    tests=0
    for d in (2,3,5,8):
        om=np.eye(d).flatten()/math.sqrt(d)
        pin=np.outer(om,om)
        for vals in [np.ones(d)/d,rng.dirichlet(np.ones(d)),np.eye(d)[0]]:
            J=np.kron(np.diag(vals),np.eye(d)/d)
            eps=identity_part(J)
            if min(vals)==0:
                assert eps==0
            else:
                assert abs(1./np.sum(1./vals)-eps)<1.e-10
                assert eps>=min(vals)**2-1e-12
                assert np.linalg.eigvalsh(J-eps*pin).min()>-1e-12
                assert np.linalg.eigvalsh(J-1.001*eps*pin).min()<-1e-12
            for delta in [1.e-4,.015,.1]:
                J_delta=(1-delta)*J+delta*pin
                eps_delta=identity_part(J_delta)
                assert abs(eps_delta-delta-(1-delta)*eps)<1.e-10
                assert math.ceil(-math.log2(eps_delta))<=7*math.log(1./(min(vals)+delta))
                tests+=1
    print('D5-D6 noisy reset thresholds:',tests)


def recovered():
    # D7 exact circular average vs midpoint quadrature.
    N=2**18
    theta=2*pi*(np.arange(N)+.5)/N
    success=.5+.5*np.mean(abs(np.sin(theta/2)))
    assert abs(success-.5-1/pi)<1.e-10
    print('D7 late immediate, echo, recovered = %.2f %.2f %.8f'%(.5,.75,success))
    # D8 independent and common labels. A short Kronecker grid integrates
    # their squared overlaps exactly. Check the two error bounds separately.
    tests=0
    for n in range(1,8):
        for same in (False,True):
            if same:
                m=n+1
                z=np.exp(1j*np.outer(theta[:8192]*32,np.arange(m)))
            else:
                m=2**n
                labels=(np.arange(m)[:,None]>>np.arange(n))&1
                angles=(2*pi/3)*np.indices((3,)*n).reshape(n,-1).T
                z=np.exp(1j*angles@labels.T)
            for p in [np.ones(m)/m,rng.dirichlet(np.ones(m))]:
                y=abs(z@p)**2
                avg=p@p
                assert abs(y.mean()-avg)<1e-10
                loss=(1-np.sqrt(np.maximum(0.,1.-y))).mean()/2.
                assert avg/4.-1.e-9<=loss<=avg/2.+1.e-9
                tests+=1
    print('D8 overlap and Helstrom inequalities:',tests)


def moving_modes():
    # Compress each flavour to two complex one-particle modes. The
    # two-time overlap of positive-frequency waves need not be real.
    I=np.eye(2)
    Z=np.diag([1.,-1.])
    X=np.array([[0.,1.],[1.,0.]])
    Y=np.array([[0.,-1j],[1j,0.]])
    def kron(ops):
        a=np.ones((1,1))
        for b in ops:a=np.kron(a,b)
        return a
    def majorana(index,axis):
        return kron([Z]*index+[axis]+[I]*(5-index))
    def paulis(m):
        return [-1j*m[(i+1)%3]@m[(i+2)%3] for i in range(3)]
    c=[majorana(j,X) for j in range(3)]
    p=paulis(c)
    vacuum=np.eye(64)[:,0]
    eye=np.eye(64)
    assert np.max(abs(p[0]@p[1]-1j*p[2]))<1.e-10
    for a in (0.,.3,.93,1.):
        for b in (0.,.32,.89):
            g=[b*majorana(j,Y)+np.sqrt(1-b*b)*majorana(j+3,X) for j in range(3)]
            f=[a*u+np.sqrt(1-a*a)*v for u,v in zip(c,g)]
            pt=paulis(f)
            if a==0:
                for m in p:
                    for n in pt:assert np.max(abs(m@n-n@m))<1.e-10
            for i in range(3):
                # Discard and prepare the positive eigenvector for p_i.
                pro=(eye+p[i])/2
                states=np.stack([pro@vacuum,pro@p[(i+1)%3]@vacuum])
                out=sum(states[j,:,None]@states[j,None,:].conj() for j in (0,1))
                assert abs(np.trace(out)-1)<1.e-10
                vals=[np.trace(out@m) for m in pt]
                assert np.max(abs(vals-a*a*np.eye(3)[i]))<1.e-10
    print('D9 CAR and product preparations: 36 reduced states with complex overlaps verified.')
    bell=np.stack([(np.kron(u,I)@I.flatten())/np.sqrt(2.) for u in (I,X,Y,Z)],axis=1)
    S=[np.kron(u,I) for u in [I,X,Y,Z]]
    rho=np.kron((I+.33*X+.28*Y-.51*Z)/2.,(I+Z)/2.)
    def red(r):return np.einsum('ijlj->il',r.reshape(2,2,2,2))
    for a in (0.,.25,.84,1.):
        rb=bell.conj().T@rho@bell
        rb*=a*a+(1-a*a)*np.eye(4)
        assert np.max(abs(red(bell@rb@bell.conj().T)-a*a*red(rho)-(1-a*a)*I/2))<1.e-10
    for _ in range(40):
        W=rng.normal(size=4)
        E=W+np.sum(abs(W))
        U=lambda t: (bell*np.exp(-1j*t*E))@bell.conj().T
        old,extra=rng.uniform(1.,19.,size=2)
        full=U(old)
        for gate in S[1:]:
            full=gate.conj().T@U(extra)@gate@full
        ideal=np.exp(-1j*extra*E.sum())*U(old-extra)
        assert np.max(abs(full-ideal))<1.e-10
    print('D10 Bell channel and 40 phase-resolved echo tests passed.')


if __name__=='__main__':
    fourier()
    verify_dilation()
    reset()
    recovered()
    moving_modes()
