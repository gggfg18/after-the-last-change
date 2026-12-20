"""Numerical illustrations of I2, I3 and I6-I8. No random tolerance decisions."""
import numpy as np
from math import pi, atan, log, ceil
from numpy.polynomial.legendre import leggauss
rng=np.random.default_rng(1605)
def c(n,k): return rng.normal(size=(n,k))+1j*rng.normal(size=(n,k))
def close(x,y,tol=2e-11): np.testing.assert_allclose(x,y,atol=tol,rtol=tol)
for n in [2,3,6,10]:
    for _ in range(12):
        h=np.sort(rng.uniform(0,8,n)); h[0]=0.
        U=lambda t:np.diag(np.exp(-1j*t*h))
        Q=np.linalg.qr(c(n,n))[0][:,:n//2]
        P=Q@Q.conj().T;W=np.eye(n)-2*P
        psi=c(n,1).ravel();psi/=np.linalg.norm(psi)
        def op(t):return U(-t)@W@U(t)
        s,d,L=rng.uniform(.1,1,3);t=s+.22;x=s+.34*L
        def D(x,t):return .5*(op(t+x+d)-op(t+x))@op(t)
        def f(t,x):return np.vdot(psi,D(x,t)@psi)
        a=np.linalg.norm((U(d)@P-P@U(d))@U(t)@psi)**2
        close(a,-f(t,0).real)
        def overlap(end,early,late):
            def branch(times):
                v=psi;prev=0.
                for w in times:
                    assert w>=prev
                    v=W@U(w-prev)@v;prev=w
                return U(end-prev)@v
            return np.vdot(branch(early),branch(late))
        def two(extra,lag):return overlap(t+extra+lag,[],[t+extra,t+extra+lag])
        close(f(t+d,x)-f(t,x),.5*(two(d,x+d)-two(d,x)-two(0,x+d)+two(0,x)))
        m=1+int((s+L+d)/d);tp=t+m*d
        def four(c,extra):return overlap(tp+x+extra,[t,t+x+c],[tp,tp+x+extra])
        close(np.vdot(D(x,t)@psi,D(x,tp)@psi),.25*(four(d,d)-four(d,0)-four(0,d)+four(0,0)))
        z=.3-.1j;E=h[n//2]
        chi=psi*(h<=E)
        close(np.vdot(chi,D(z,t)@psi)*np.exp(-1j*E*z),.5*sum(sign*np.vdot(chi,U(-t-lag)@np.diag(np.exp(-1j*(E-h)*z))@W@U(z)@U(t+lag)@op(t)@psi) for lag,sign in [(0,-1),(d,1)]))
        assert abs(np.vdot(chi,D(z,t)@psi)*np.exp(-1j*E*z))<=1+1e-11
        r=a/(64*(1+h.max()));y=pi*r*a/32
        om=np.arctan2(L*y,(s-r)*(s+L-r)+y*y)/pi
        assert om>0 and (1+5*a/8)*a/16<=a/8
        logN=log(2)+(2/om)*log(2/a)
        assert logN>0
print("I2/I3: 48 exact schedules, real-time amplitudes, complex truncated rows, Poisson constants OK")
X=np.array([[0,1],[1,0]]);Y=np.array([[0,-1j],[1j,0]]);Z=np.diag([1,-1])
pauli=[X,Y,Z];e=np.eye(2);I=np.eye(4);K=sum(np.kron(a,a) for a in pauli)
S=(I-K)/4
close(S@S,S)
u,w=leggauss(160);u=.5*(1+u);w=w*.5
f=np.exp(-1/(u*(1-u)));f=f/np.sqrt(w@f**2)
# A compact smooth window, T = 1. Integrate the positive-frequency kernel independently.
b=lambda s: ((w*f)[:,None]*(w*f)[None,:]/(s+u[:,None]-u[None,:])).sum()/pi
A=(w@f)**2/pi
for s in [1,1.25,2.25,4]:
    o,j=leggauss(640);o=(o+1)*100
    material=np.exp(-1j*np.outer(o,u))@(w*f)
    close((100*j*abs(material)**2)@np.exp(-1j*o*s)/pi,-1j*b(s),3e-9)
    rho=lambda v:(I-b(v)**2*K)/4
    D=rho(s)-rho(s+1)
    delta=b(s)**2-b(s+1)**2
    close(np.abs(np.linalg.eigvalsh(D)).sum()/2,3*delta/4)
    close(np.trace(D@S),3*delta/4)
    for k in range(60):
        v=rng.normal(size=3); v/=np.linalg.norm(v)
        V=sum(t*M for t,M in zip(v,pauli))
        close(np.trace((I-np.kron(V,V))@D/2),delta/2)
    print("I6/I7: s = %.2f, d = T = 1, b = %.9g, classical = %.9f, qubit = %.9f"%(s,b(s),.5+delta/4,.5+3*delta/8))
for s in [10,100,1000,10000]:
    delta=b(s)**2-b(s+1)**2
    assert abs(delta*s**3/(2*A*A)-1)<2/s
    deg=lambda r: log((b(s)**2-b(r)**2)**2/(b(2*s)**2-b(2*r if r==2*s else 2*s+1)**2)**2,2)
    print("I8: s =",s,"exponents %.7f, %.7f"%(deg(s+1),deg(2*s)))
assert abs(deg(s+1)-6)<.001 and abs(deg(2*s)-4)<.001
for k in [2,3,4]:
    e=np.eye(k);U=list(e)
    for a in range(k):
        for j in range(a):
            U += [(e[a]+z*e[j])/np.sqrt(2) for z in [1,1j]]
    M=[]
    for u in U:
        P=np.outer(u,u.conj())
        W=e-2*P
        x=c(k,k)
        def m(B):return B@x@B.conj().T
        A=m(e-P)-m(P)
        B=(m(e+1j*W)-m(e-1j*W))/(4j)
        close(A+B,W@x);close(A-B,x@W)
        for v in U:
            v=v*np.exp(-1j*np.angle(np.vdot(u,v)))
            w=(u+v)/np.linalg.norm(u+v)
            Q=np.outer(v,v.conj());L=Q@np.outer(w,w.conj())@P
            weight=((1+abs(np.vdot(u,v)))/2)**2
            close(m(L),Q*np.vdot(u,x@u)*weight)
            M.append(np.kron(L.conj(),L).ravel())
    assert np.linalg.matrix_rank(M)==k**4
print("I9/I10: polarization, projection branch weights and full process ranks 16, 81, 256 OK")
