"""Checks for a conserved bit and a newly made *correlation* (MW57-62).
The continuum proof is analytic. Quadrature here tests finite samples only.
No external observer, controls, or second copy is part of the construction.
"""
from math import pi, sqrt
import numpy as np
from scipy.linalg import block_diag, expm
from scipy.integrate import quad
from scipy.interpolate import CubicSpline
from scipy.special import betainc, beta as beta_fn, exp1, zeta
from numpy.polynomial.legendre import leggauss

def close(a,b,tol=3e-10):
    np.testing.assert_allclose(a,b,atol=tol,rtol=0)
def adj(a):
    return a.conj().T
def comm(a,b):
    return a@b-b@a
def sq(a):
    q,u=np.linalg.eigh(a)
    assert q.min()>-1.e-12
    return (u*np.sqrt(np.maximum(0,q)))@adj(u)
def projector(a):
    return np.outer(a,a.conj())
I=np.eye(2)
X=np.array([[0.,1],[1.,0]])
Y=np.array([[0.,-1j],[1j,0]])
Z=np.diag([1.,-1.])

def conserved():
    # Preserving the classical Z label allows R-controlled S gates.
    # But imposing the same complete-state outputs forces them to commute
    # with Omega on its support. A nonzero beta breaks both Z_R blocks.
    zr=np.kron(Z,I)
    controlled=block_diag(I,X)
    close(comm(controlled,zr),0.)
    assert np.linalg.norm(comm(controlled,np.kron(X,I)))>1.
    d=4
    for beta in [0,.13,.98]:
        omega=(np.eye(4)+beta*np.kron(Z,Z))/4
        basis=np.eye(d*d).reshape(-1,d,d)
        matrix=np.stack([np.r_[comm(zr,b).ravel(),comm(omega,b).ravel()]
                         for b in basis],axis=1)
        _,s,vh=np.linalg.svd(matrix,full_matrices=False)
        joint=adj(vh)[:,s<1.e-9].T.reshape(-1,d,d)
        assert len(joint)==(8 if beta==0 else 4)
        if beta:
            assert all(np.max(np.abs(comm(a,b)))<1.e-12
                       for a in joint for b in joint)
            assert np.linalg.norm(comm(controlled,omega))>.03
    # MW62 contrast. Preserving only the *state* allows mixing R labels.
    q=np.eye(4)[:,[0,3,1,2]]
    mix=q@block_diag(X,X)@adj(q)
    close(comm(omega,mix),0)
    assert np.linalg.norm(comm(mix,zr))>1
    print("Conserved classical label allows controls. Joint commutant dimensions 8,4,4.")

def dilation():
    # Finite example verifying the operator lift. It recurs and is not
    # a numerical replacement for the positive continuous-spectrum model.
    rng=np.random.default_rng(470660)
    def vec(n):
        x=rng.normal(size=n)+1j*rng.normal(size=n)
        return x/np.linalg.norm(x)
    beta=.81
    b=vec(3); a=vec(4); x=np.kron(b,a); n=len(x)
    Q=projector(b); C=np.eye(len(b))-Q
    rmat=rng.normal(size=(4,4))+1j*rng.normal(size=(4,4))
    D=(rmat+adj(rmat));D/=np.linalg.norm(D,ord=2)
    h1=np.diag(np.arange(3));h2=np.diag(2*np.arange(4))
    h=np.kron(h1,np.eye(4))+np.kron(np.eye(3),h2)
    uv=[np.eye(2*n)[:,k*n:(k+1)*n] for k in range(2)]
    aux=uv[0]@x
    hs=[]
    for r in (1,-1):
        w=[]
        for j in (0,1):
            A=(1-j)*np.kron(Q,np.eye(4))+np.kron(C,(np.eye(4)+r*beta*D)/2)
            w.append(np.vstack([uv[j]@sq(A),uv[1-j]@sq(np.eye(n)-A)]))
            close(w[-1]@x,np.kron(I[:,j],aux),4.e-8)
        W=np.column_stack(w)
        close(adj(W)@W,np.eye(2*n))
        hs.append(W@block_diag(h,h)@adj(W))
    H=block_diag(*hs)
    close(H,adj(H))
    assert np.linalg.eigvalsh(H).min()>-1.e-12
    close(comm(H,np.kron(Z,np.eye(4*n))),0.)
    assert np.linalg.norm(comm(H,np.kron(np.kron(I,Z),np.eye(2*n))))>.1
    init=np.kron(np.eye(4)/4,projector(aux))
    for t in (-.8,0,.25,1.3,3.,2*pi):
        U=expm(-1j*t*H)
        out=U@init@adj(U)
        marginal=np.trace(out.reshape(4,2*n,4,2*n),axis1=1,axis2=3)
        bt=expm(-1j*t*h1)@b;at=expm(-1j*t*h2)@a
        val=beta*(bt.conj()@C@bt)*(at.conj()@D@at)
        close(marginal,(np.eye(4)+val*np.kron(Z,Z))/4,6.e-8)
    close(out,init)
    print("Single 96-dimensional Hamiltonian, product input, retained label, finite recurrence.")

def wanted(t,c):
    y=np.clip((t-1)/2,0.,1.)
    base=betainc(14,14,y)
    vel=(y*(1-y))**13/(2*beta_fn(14,14))
    x=np.maximum(1,t)
    return base,base*(1+(c/x)**2),vel*(1+(c/x)**2)-2*c*c*base/x**3

def overlap(s):
    # K(s)=7 int_0^1 u^6/(1+su)^4 du. Independent energies are nonnegative.
    u,w=leggauss(60);u=(1+u)/2
    return sum((3.5*mass*t**6)/(1+s*t)**4 for t,mass in zip(u,w))

def inverse_sample(period,L,c):
    # Periodize F_c' analytically (right tail -2c^2/t^3).
    # The correction multiplier removes the zero-frequency ramp.
    step=1/256
    n=round(period/step)
    t=(np.arange(n)-n//2)*step
    _,F,g=wanted(t,c)
    gp=g-2*c*c/period**3*zeta(3,1+t/period)
    close(gp.sum()*step,1.)
    omega=np.fft.rfftfreq(n,step)*2*pi
    mask=(omega>0)&(omega<=128)
    k=overlap(omega[mask]/L)
    assert np.all(k+1.e-13>=(1+omega[mask]/L)**(-4))
    du=np.fft.rfft(gp)
    corr=np.zeros_like(du)
    corr[mask]=du[mask]*(1/k-1)/(1j*omega[mask])
    return t,F+np.fft.irfft(corr,n)

def kernel(x,L):
    # Independent position-space computation via the exponential integral.
    # DLMF 8.19.12, then integration by parts for large imaginary argument.
    z=-1j*L*x
    val=np.zeros_like(z)
    zero=(x==0);m=(~zero)&(np.abs(z)<=40);tail=np.abs(z)>40
    val[zero]=1/3
    zm=z[m]
    v=np.exp(zm)*exp1(zm)
    for j in (1,2,3): v=(1-zm*v)/j
    val[m]=v
    w=1/z[tail];p=w.copy();v=w.copy()
    for j in range(1,18):
        p*=-(3+j)*w
        v+=p
    val[tail]=v
    return 7*L*np.abs(val)**2/(2*pi)

def finite_channel():
    # A separate isometric check with a full channel, including coherences.
    # Testing the four input matrix units also fixes extension by an idle reference.
    b=np.array([1.,2.])/sqrt(5)
    bo=np.array([-2.,1.])/sqrt(5)
    n=3
    a=np.array([1.,2.,3.j])/sqrt(14)
    fft=np.fft.fft(np.eye(n),axis=0,norm="ortho")
    E1=np.arange(2);E2=2*np.arange(n)
    h=np.diag((E1[:,None]+E2[None,:]).ravel())
    start=np.kron(I,np.r_[a,np.zeros(4*n)][:,None])
    P=np.eye(4)/2
    B=np.kron(I,Z)/2
    eye_ch=projector(I.ravel())
    beta=.84
    f=np.array([.2,.4,1.06]); d=np.array([.01,-.02,.008])
    for r in (1,-1):
        W=np.zeros((2,5*n,2,2*n),complex)
        for j in (0,1):
            W[j,:n,j,:]=np.kron(b,np.eye(n))
        for i in range(n):
            choi=P+r*beta*f[i]*B-d[i]*(eye_ch-P)
            assert np.linalg.eigvalsh(choi).min()>0
            root=sq(choi)
            for k in range(4):
                L=root[:,k].reshape(2,2).T
                W[:,n+4*i+k,:,:]=L[:,:,None]*np.kron(bo,fft[i])
        W=W.reshape(10*n,4*n)
        close(adj(W)@W,np.eye(4*n))
        close(W@np.kron(I,np.kron(b,a)[:,None]),start)
        H=W@np.kron(I,h)@adj(W)
        for t in [-1.3,0.,.7,2.3]:
            bt=b*np.exp(-1j*t*E1)
            probs=abs(fft@(a*np.exp(-1j*t*E2)))**2
            q=abs(np.vdot(b,bt))**2
            U=expm(-1j*t*H)@start
            actual=np.zeros((4,4),complex)
            for i,j in np.ndindex(2,2):
                joint=np.outer(U[:,i],U[:,j].conj())
                actual[2*i:2*i+2,2*j:2*j+2]=np.trace(
                    joint.reshape(2,5*n,2,5*n),axis1=1,axis2=3)
            want=P+(q-(1-q)*(d@probs))*(eye_ch-P)+(1-q)*r*beta*(f@probs)*B
            close(actual,want)
    print("Isometry with position-conditioned channels: every Choi entry checked.")

def continuum():
    c=.1
    L=32.
    beta=.84
    for y in (.0,.5,2.,35.):
        close(overlap(y),quad(lambda e:7/((1+e)*(1+e+y))**4,0,np.inf,
                              epsabs=1.e-13)[0])
    B=96
    dx=1/2048
    x=np.arange(-B,B+dx/2,dx)
    k=kernel(x,L)
    mass=k.sum()*dx
    assert 1-28/(pi*L*B)<mass<1.
    for period in (256,512,1024):
        grid,f=inverse_sample(period,L,c)
        _,f0=inverse_sample(period,L,0.)
        f2=f-f0
        # Triangle inequality for the unnormalized Choi matrix.
        margin=.5*np.min(1-beta*abs(f)-3*abs(f2))
        assert margin>.02
        assert beta*np.max(abs(f))<.995
        spline=CubicSpline(grid,f)
        spline2=CubicSpline(grid,f2)
        errors=[]
        for t in [-8,-.1,0,.3,.98,1.,1.27,1.8,2.,2.4,2.9,3.,7.,20.]:
            # k is even. The integral tails have limiting weights 0 and 1.
            val=dx*np.dot(k,spline(t-x))+(1-mass)/2
            exact=wanted(t,c)[0]
            gamma=c*c/(t*t+c*c)
            val2=dx*np.dot(k,spline2(t-x))
            errors.extend([abs((1-gamma)*val-exact),abs((1-gamma)*val2-gamma*exact)])
        print("Continuous deconvolution, period %d, sampled beta*max|f| %.6f, max write error %.3e"
              %(period,beta*np.max(abs(f)),max(errors)))
        assert max(errors)<.001
    print("Sampled lower bound on unnormalized Choi eigenvalues %.6f"%margin)
    print("Time-independent write checked at early, transitional and late samples; no claim from sampling alone.")

def high_accuracy():
    # Dimensionless T=1. Do not subtract two nearly equal tail probabilities:
    # integrate the small tail directly and cancel the analytic main terms.
    from scipy.integrate import cumulative_trapezoid
    b=16
    step=1/8192
    n=65536
    grid=step*(np.arange(n)-n//2)
    ix=np.arange(n+1)*step
    def switch(z):
        return betainc(14,14,np.clip(z,0.,1.))
    early=1-switch((grid-1/8)*8)
    late=switch((grid-3/4)*8)
    freq=np.fft.rfftfreq(n,step)*2*pi
    chosen=freq<=4096
    K=overlap(freq[chosen])
    def invert(w):
        t=np.fft.rfft(w)
        t[chosen]/=K
        t[~chosen]=0.
        return np.fft.irfft(t,n)
    # Independent signed corrections via linear convolution on a larger grid.
    # The tails of u,v, rather than the probability plateau, vanish here.
    from scipy.signal import fftconvolve
    kt=kernel((np.arange(2*n-1)-n+1)*step,1.)
    def forward(f):
        return fftconvolve(kt,f,mode="valid")*step
    for m in (8,12,16,24,32):
        eta=2.**(-m)
        rc=np.sinc(b*ix/pi)**(2*m)
        tails=-cumulative_trapezoid(rc[::-1],ix[::-1],initial=0.)[::-1]
        tails/=2*tails[0]
        side=tails[np.rint(abs(grid-.5)/step).astype(int)]
        left=np.where(grid<.5,side,1.-side)
        right=np.where(grid>=.5,side,1.-side)
        gamma=np.sinc(b*grid/pi)**(2*m)
        ratio=np.divide(gamma,1.-gamma,out=np.zeros_like(gamma),where=late>0)
        raw=-early*left+late*(right+ratio)
        u=(1.-eta)*raw/eta
        v=late*ratio/eta
        fu=invert(u); fv=invert(v)
        # Choi matrix lower eigenvalue is at least (1-|fu|-3|fv|)/2.
        strength=np.max(abs(fu)+3*abs(fv))
        assert strength<1.
        outu=forward(fu);outv=forward(fv)
        err=max(np.max(abs(outu-u)),np.max(abs(outv-v)))
        assert err<2.e-7
        # Coefficients relative to eta; interval endpoints are included.
        pre=(grid<=0); post=(grid>=1)
        pre_r=(1.-gamma)*((1-eta)*left/eta+outu)
        post_r=(1.-gamma)*(outu-(1.-eta)*(right+ratio)/eta)
        post_id=gamma/eta-(1.-gamma)*outv
        assert np.max(abs(pre_r[pre]))<=err+1.e-14
        assert np.max(abs(post_r[post]))<=err+1.e-14
        assert np.max(abs(post_id[post]))<=err+1.e-14
        # Main wave and switch each have energy mean mb. The correction
        # spectrum is unbounded; it has mean 1/6 with weight eta.
        wave=np.exp(1j*m*b*grid)*np.sinc(b*grid/pi)**m
        energy=np.fft.fftfreq(n,step)*2*pi
        prob=abs(np.fft.fft(wave))**2
        prob/=np.sum(prob)
        leak=np.sum(prob[(energy<0)|(energy>2*m*b)])
        assert leak<1.e-14
        close(prob@energy,m*b,1.e-8)
        mean=m*b*(2.-eta)+eta/6
        assert mean<=2*b*np.log2(1/eta)
        print("High accuracy m=%d beta=%.12f ET=%.6f max correction %.3e "
              "sampled coefficient residual/eta %.3e"%(m,1-eta,mean,strength,err))

if __name__=='__main__':
    conserved()
    dilation()
    finite_channel()
    continuum()
    high_accuracy()
