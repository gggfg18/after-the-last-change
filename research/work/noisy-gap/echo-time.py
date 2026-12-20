"""Finite checks for H, not proofs of the continuum limits."""
import itertools
import math
import numpy as np
from scipy.integrate import quad

rng=np.random.default_rng(204332)
pi=math.pi


def shift_test():
    def f(v):return math.exp(4-1/(v*(1-v))) if 0<v<1 else 0.
    def raw(s):return quad(lambda x:f(x)*f(x+s),0,max(0.,1-s),epsabs=1e-13)[0]
    c=lambda s:raw(abs(s))/raw(0.)
    for t,D in [(3.,.13),(15.,3.),(1.,.22)]:
        assert c(t)==c(t+D)==0
        for s in np.linspace(0.,t-1,12):
            assert c(t-s)==c(t+D-s)==0
        s=t-1+min(1.,D)/2
        assert c(t-s)>0 and c(t+D-s)==0
    print('H2 coherence support and strict-onset checks passed.')


def polynomial():
    theta=2*pi*np.arange(3)/3
    def g(t):return (np.exp(-1j*t)+4-2*np.exp(1j*t))/(3*math.sqrt(3))
    u=2*pi*np.arange(801)/801
    assert np.max(abs(abs(g(u))**2-(1.-(8./27.)*(np.cos(u)+.5)**2)))<1.e-13
    val=abs(np.mean(g(theta)*(1-np.exp(-1j*theta))))
    assert abs(val-2/math.sqrt(3))<1.e-12
    assert abs(val-np.mean(abs(1-np.exp(-1j*theta))))<1.e-12
    for r in [3.1,4.,5.5,10.]:
        for lam in [r,1.5*r-1.5,2*r-3-1.e-6]:
            J=[j for j in range(-25,26) if abs(1+j*(r-1))<=lam+1.e-10]
            assert J==[-1,0,1]
    # The variable below is z=exp(i Delta omega/2). Build
    # isometric polynomials by products, strip off their leading
    # coefficient ranges, then reconstruct the measured effects.
    eye=np.eye(4)
    for degree in [1,2,3,4,5]:
        def U():
            return np.linalg.qr(rng.normal(size=(4,4))+1j*rng.normal(size=(4,4)))[0]
        pol=[U()[:,:2]]
        for _ in range(degree):
            R=U()[:,:2]
            P=R@R.conj().T
            old=pol
            pol=[np.zeros((4,2),complex) for k in range(len(old)+1)]
            for i,C in enumerate(old):
                pol[i]+=(eye-P)@C
                pol[i+1]+=P@C
        src=pol
        factors=[]
        for _ in range(degree):
            R=np.linalg.qr(pol[-1])[0]
            P=R@R.conj().T
            assert np.linalg.norm(P@pol[0])<1.e-9
            pol=[(eye-P)@pol[j]+P@pol[j+1] for j in range(len(pol)-1)]
            factors.append(P)
        for z in np.exp(1j*u[::40]):
            a=sum(z**j*C for j,C in enumerate(src))
            b=pol[0]
            for P in reversed(factors):
                b=(eye+(z-1)*P)@b
            assert np.linalg.norm(a-b)<1.e-9
            assert np.linalg.norm(a.conj().T@a-np.eye(2))<1.e-10
    print('H3-H5 spectral peeling and three-node optimum %.9f'%(0.5+val/4))


def labels():
    I=np.eye(2)
    X=np.array([[0.,1.],[1.,0.]])
    Z=np.diag([1.,-1.])
    sig=[I,Z,X,X@Z]
    bell=np.stack([np.kron(v,I)@I.flatten()/math.sqrt(2) for v in sig])
    labels=range(4)
    for j,g in itertools.product(labels,repeat=2):
        phase=(-1)**((g%2)*(j//2))
        err=np.linalg.norm(np.kron(sig[g],I)@bell[j]-phase*bell[j^g])
        assert err<1.e-12
    # Tensor order S,B,R,G. Coherently copy relative phase labels,
    # keeping the final Bell index k as the common reference.
    for _ in range(10):
        phi=np.exp(1j*rng.normal(size=4))
        y=np.zeros((4,2,4),complex)
        for j,g in itertools.product(labels,repeat=2):
            phase=(-1)**((g%2)*(j//2))
            y[:,(j^g)//2,g]+=.25*phase*phi[j]*(np.kron(sig[g],I)@bell[j])
        z=np.zeros_like(y)
        for k,g in itertools.product(labels,repeat=2):
            z[:,k//2,g]+=.25*phi[k^g]*bell[k]
        assert np.linalg.norm(z-y)<1.e-12
    # Exact phase average for these quadratic expressions using
    # four independent binary phases rather than random sampling.
    phase=np.array(list(itertools.product((-1,1),repeat=4)))
    results=[]
    for m in range(1,5):
        hit=[]
        for k in labels:
            for subset in itertools.combinations(labels,m):
                val=np.mean(np.abs(np.mean(phase[:,[k^g for g in subset]],axis=1))**2)
                assert abs(val-1/m)<1.e-12
                hit.append(val)
        results.append(1-np.mean(hit)/2)
    print('H6-H7 Bell steering, initial and late success levels',*(f'{p:.9f}' for p in results))


def limit(n):
    # By rotation invariance set the first of the four independent
    # phases to one. A deterministic finite grid checks the integral.
    z=np.exp(2j*pi*np.arange(n)/n)
    z2=1+z[:,None]+z[None,:]
    v=sum(float(np.mean(np.sqrt(np.maximum(0.,1-abs((z2+x)/4)**2)))) for x in z)/n
    return (1+v)/2


def projection(z):
    return np.outer(z,z.conj())


def paired_angles():
    # H9. A degree-N effect near the origin cancels its first-order
    # gain on opposite directions. Test nonuniform weights as well.
    for d in (2,4):
        v=np.sqrt(rng.dirichlet(np.ones(d)))
        rho=projection(v)
        direction=np.r_[rng.random(d-1),0.]
        z=rng.normal(size=d)+1j*rng.normal(size=d)
        z/=np.linalg.norm(z)
        for N in (1,8,80):
            u=.001/N
            pair=0.
            for sign in (-1,1):
                th=sign*u*direction
                K=rho-projection(v*np.exp(-1j*th))
                eig=np.linalg.eigvalsh(K)
                g=math.sqrt(sum(4*v[j]**2*v[l]**2*math.sin((th[j]-th[l])/2)**2
                                for j,l in itertools.combinations(range(d),2)))
                assert abs(eig[0]+g)+abs(eig[-1]-g)<1.e-12
                E=projection(z*np.exp(-1j*N*th))
                pair+=np.trace(E@K).real
            assert abs(pair)<=10*N*u*u
    print('H9 paired-angle and trace-distance checks passed.')


def majority9(p):
    return sum(math.comb(9,j)*p**j*(1-p)**(9-j) for j in range(5,10))


def phase_test():
    # H10. Use explicit diagonal gates, including all common phases,
    # then compare the actual phase-estimation circuit to the formula.
    for d in (2,4):
        v=np.ones(d)/math.sqrt(d)
        I=np.eye(d)
        J=np.eye(2*d)
        A=np.vstack((I,I))/math.sqrt(2)
        R=2*projection(v)-I
        for k in range(d):
            if d==2:
                freq=np.array([rng.normal(),0.])
                common=max(-freq[0],0.)
            else:
                freq=rng.normal(size=d)[np.arange(d)^k]
                common=np.sum(abs(freq))
            t,delta=8.1,3.7

            def gate(s,shift):
                return np.diag(np.exp(-1j*s*(np.roll(freq,shift)+common)))

            def inverse(s):
                z=I
                for j in range(1,d):
                    z=z@gate(s,j)
                return z

            def scalar(s):
                return np.exp(-1j*s*(freq.sum()+d*common))

            D=gate(delta,0)
            w=D@v
            K=projection(v)-projection(w)
            assert np.linalg.norm(inverse(t)@gate(t,0)-scalar(t)*I)<1.e-12
            assert np.linalg.norm(inverse(t)@gate(t+delta,0)@v-scalar(t)*w)<1.e-12
            zero=np.zeros_like(I)
            for active in [False,True]:
                W=np.block([[R if active else I,zero],
                            [zero,D@(-R if active else I)@inverse(delta)/scalar(delta)]])
                # The bypass for the first block is D @ inverse(delta),
                # also factored by the same scalar(delta).
                assert np.linalg.norm(D@inverse(delta)/scalar(delta)-I)<1.e-12
                Q=(2*A@A.T-J)@W if active else W
                assert np.linalg.norm(Q@Q.conj().T-J)<1.e-12
                if not active:assert np.linalg.norm(Q-J)<1.e-12
            assert np.linalg.norm(A.T@W@A-K)<1.e-12
            eig,vec=np.linalg.eigh(K)
            for h in (0,d-1):
                eta=eig[h]
                x=A@vec[:,h]
                assert np.linalg.norm((Q+Q.conj().T)@x-2*eta*x)<1.e-11
                for n in (6,14,30):
                    # n=2 mod 4 keeps the phase grid off cosine zeros.
                    y=np.empty((n,2*d),complex)
                    y[0]=x
                    for j in range(1,n):y[j]=Q@y[j-1]
                    prob=np.sum(abs(np.fft.fft(y,axis=0)/n)**2,axis=1)
                    phi=math.acos(max(-1.,min(1.,eta)))
                    approx=sum(abs(np.fft.fft(np.exp(s*1j*np.arange(n)*phi))/n)**2
                               for s in (-1,1))/2
                    assert np.linalg.norm(prob-approx)<1.e-11
                    bad=np.cos(2*pi*np.arange(n)/n)*eta<0
                    p=float(prob[bad].sum())
                    maj=majority9(p)
                    assert 0<=maj<=(2**9)*p**5+1.e-12
                    assert abs(maj-majority9(float(approx[bad].sum())))<1.e-11
    print('H10 inverse phases, controlled bypass, compression and sign tests passed.')


def interpolation():
    for N,q in [(2,0),(9,1),(24,3),(61,5)]:
        n=np.arange(1,2*N-1,2)
        b=(1/np.tan(pi/(2*N))+(2*N-n)/np.tan(n*pi/(2*N)))/N**2
        x=pi*np.arange(16*N)/(16*N)
        B=b@np.sin(np.outer(n,x))
        A=np.zeros_like(x)
        for j in range(1,q+1):
            l=2*j+1
            A+=b[-j]*(np.cos((2*N-l)*x)-np.cos(l*x))
        g=np.exp(1j*x)*(A-1j*B)
        h=np.fft.fft(g)/len(x)
        assert np.max(abs(g))<1+1.e-11
        assert abs(h[0]-h[1]-2/N/np.tan(pi/(2*N)))<1.e-11
        assert np.max(abs(h[N-q:len(x)-N+2]))<1.e-11
    print('H11 interpolation, asymmetric support and coefficient checks passed.')


if __name__=='__main__':
    shift_test()
    polynomial()
    labels()
    x,y=limit(64),limit(128)
    assert abs(x-y)<2.e-6 and .875<y<.5+math.sqrt(3)/4
    print('H8 integral by a finite grid, approximately %.6f'%y)
    paired_angles()
    phase_test()
    interpolation()
