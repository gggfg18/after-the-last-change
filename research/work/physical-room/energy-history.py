"""E2-E12. Exhaust all schedules in small models, independent algebra and rational checks."""
import itertools
import numpy as np
from fractions import Fraction as R
rng=np.random.default_rng(305251)
def g(k,x):
    return x/(2-x)*(1-(1-x)**(2*k))
a,b,c=[R(i,100) for i in (8,9,10)]
gap=g(15,b)-(g(15,a)+g(15,c))/2
print('strict 15-check gap',float(gap))
assert gap>0
for n in range(1,11):
    for t in [0,.01,.12,.57,.85,1.]:
        m=n+1; psi=np.r_[t**.5,np.full(m,((1-t)/m)**.5)]
        u=np.r_[1.,np.exp(-2j*np.pi*np.arange(m)/m)]
        for bits in itertools.product([0,1],repeat=n):
            v=psi
            for x in bits:
                v=u*v
                if x: v=v-psi*np.vdot(psi,v)
            assert abs(1-np.linalg.norm(v)**2-g(sum(bits),t))<3e-13
        # At fixed t<1 give a small extra amplitude to a separate ground state.
        # A mesh of m equally spaced phases, with a small negative target moment.
        if t<1:
            delta=(1-t)/(3*m)
            v=np.r_[(t+delta)**.5,np.sqrt(np.full(m,(1-t)/m)-np.eye(m)[0]*delta)]
            assert all(abs(np.vdot(v,u**i*v)-t)<1e-12 for i in range(1,n+1))
for rep in range(100):
    n=12;q=4
    basis=np.linalg.qr(rng.normal(size=(n,n))+1j*rng.normal(size=(n,n)))[0]
    S=basis[:,:7]@basis[:,:7].conj().T;B=S[:q,:q]
    x=rng.normal(size=q);x=x/np.linalg.norm(x)
    v=np.r_[x,np.zeros(n-q)];loss=0
    for j in range(20):
        v=S@v
        assert np.linalg.norm(v[:q]-B@np.linalg.matrix_power(np.eye(q)-B,j)@x)<1.e-12
        loss+=np.linalg.norm(v[:q])**2
        v[:q]=0.
    tr=np.vdot(x,B@x).real
    full=np.vdot(x,B@np.linalg.solve(2*np.eye(q)-B,x)).real
    assert tr/(2-tr)-1e-10<full and loss-1e-10<full<loss+1/41
for N in range(1,9):
    M=N+1
    p=np.ones(N)/N;state=np.eye(M)[0,:,None]*np.sqrt(p)[None,:]
    # Chronological measurement of any subset. Each label is a column.
    blank=np.arange(M)[:,None]<np.arange(1,M)[None,:]
    parts=[blank]+[(~blank)&(np.arange(N)[None,:]==j) for j in range(N)]
    for bits in itertools.product([0,1],repeat=N):
        cur={():state}
        for yes in bits:
            cur={key:np.roll(x,1,axis=0) for key,x in cur.items()}
            if yes:
                cur={key+(j,):x*P for key,x in cur.items() for j,P in enumerate(parts) if np.linalg.norm(x*P)>1.e-13}
        ideal={}
        for j in range(1,N+1):
            rec=tuple(j if i>=j else 0 for i in range(1,M) if bits[i-1])
            ideal[rec]=ideal.get(rec,0)+1/N
        assert ideal.keys()==cur.keys()
        assert max(abs(np.linalg.norm(x)**2-ideal[key]) for key,x in cur.items())<1e-12
    # Transform site and date amplitudes to oscillator energy coordinates.
    def energy(x):
        y=np.fft.fft2(x,norm='ortho')
        return np.sum(abs(y)**2*(np.arange(M)[:,None]+M*np.arange(N)[None,:]))
    last=np.roll(state,N,axis=0)
    assert abs(energy(state)-N/2)<1e-12 and abs(energy(last)-N/2)<1e-12
    after=sum(energy(P*last) for P in parts)
    assert abs(after-(N*N+N-1)/2)<1e-12
for n in (1,2,10,100,1000):
    lb=sum(R(i*i-1,2*n) for i in range(1,n+1))
    assert lb==R((n-1)*(2*n+5),12)
    print('steps, initial, after lower, construction',n,n/2,float(lb),(n*n+n-1)/2)
print("E OK. All nonconsecutive schedules through 10 for flag and through 8 for date.")

# E13-17. Compare the exact trace-decreasing mixture and the scalar renewal recursion.
for n in [4,9,16]:
    t=.23
    thetas=rng.uniform(0,2*np.pi,6)
    phases=np.exp(1j*np.r_[thetas,2*np.pi*np.arange(2*n)/(2*n)])
    psi=np.sqrt(np.r_[np.full(6,t/6),np.full(2*n,(1-t)/(2*n))])
    Q=np.outer(psi,psi);P=np.eye(len(psi))-Q
    for p in [.02,.2,.7,.97]:
        x=psi.copy();rho=Q
        S=[];d=[0.]
        for k in range(1,n+1):
            tmp=phases*x
            S.append(abs(np.vdot(psi,tmp))**2)
            x=tmp-p*Q@tmp
            prob=p*sum(S)+p*(1-p)*sum(S[j]*d[k-j-1] for j in range(k))
            d.append(prob)
            tmp=phases[:,None]*rho*phases[None,:].conj()
            rho=(1-p)*tmp+p*P@tmp@P
            assert abs(prob+np.trace(rho)-1)<2e-12
            assert prob<=t/(2-t)+1e-12
# E16: Perturb the uniform circular density by a trigonometric polynomial.
delta=.042;t=.43
for trial in range(350):
    steps=np.sort(rng.choice(np.arange(1,180),size=int(rng.integers(1,65)),replace=False))
    def coeff(n):return t+(1-t)*delta*((abs(n)==3).astype(float)+(abs(n)==7).astype(float))
    L=np.tril(coeff(steps[:,None]-steps),k=-1)
    y=np.linalg.solve(np.eye(len(steps))+L,coeff(steps))
    y0=t*(1-t)**np.arange(len(steps))
    assert np.linalg.norm(y-y0)<=4*(1-t)*(2*delta)+1e-12
for t in [.02,.1,.33,.95,1.]:
    for p in [.01,.05,.5,.95]:
        # mixture t atom + (1-t) Haar: h=t*z/(1-z)
        Sp=t*t/(1-(1-p*t)**2)
        D=p*Sp/(1-p*(1-p)*Sp)
        assert abs(D-t/(2-t))<1.e-11
print('E13-17 OK. 12 independent renewal checks, 350 perturbed schedules, 20 atomic benchmarks.')
