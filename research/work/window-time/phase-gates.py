"""Finite diagnostics for F. Synthetic Gaussian data; none of these establish asymptotic rates."""
import numpy as np
from itertools import product
from math import factorial
rng=np.random.default_rng(139)
I=np.eye(2,dtype=complex)
Z=np.diag([1.,-1.])
def T(i):
    t=(i%3)*2*np.pi/3
    return -1j*np.array([[0,np.exp(-1j*t)],[np.exp(1j*t),0]])
def check_noise():
    """Exact expectation under common Gaussian noise by spectral histories."""
    n=6
    grid=np.arange(n)
    M=.64**abs(grid[:,None]-grid[None,:])
    N=.67**abs(grid[:,None]-grid[None,:])*.98
    T0=M+2*np.diag(np.sum(abs(M-N),axis=1))
    for A in (M,N):
        r=np.sum(abs(M-N),axis=1)
        S=T0-A-np.diag(r)
        assert np.linalg.eigvalsh(S)[0]>-1e-12
        assert np.all(np.sum(abs(S),axis=1)<=2*r+1e-12)
        psi=np.array([1.,1j])/np.sqrt(2)
        paths=np.array(list(product((0,1),repeat=n)))
        amp=np.tile(psi,(len(paths),1))
        coeff=np.zeros_like(paths,dtype=float)
        b=[]
        for j in range(n):
            H=1j*T(j)
            E=np.array([(I+H)/2,(I-H)/2])
            g=np.array([.13+.02*j,-.21])
            coeff[:,j]=g[paths[:,j]]
            amp=np.einsum('ijk,ik->ij',E[paths[:,j]],amp)
        def overlap(extra):
            v=coeff[:,None,:]-coeff[None,:,:]
            k=np.exp(-.5*np.einsum('ijk,kl,ijl->ij',v,A,v))
            if extra is not None:
                k*=np.exp(-.5*np.diag(coeff@extra@coeff.T))[None,:]
            return (k*(amp.conj()@amp.T)).sum()
        assert abs(overlap(None)-1)<1e-12
        for j in range(n):
            v=coeff[:,None,:]-coeff[None,:,:]
            k=np.exp(-.5*np.einsum('ijk,kl,ijl->ij',v,A,v))
            cost=(k*(amp.conj()@amp.T)*(coeff[:,j]**2)).sum()
            assert abs(cost.imag)<1e-12 and cost.real>0
            b.append(cost.real)
        loss=1-overlap(T0-A).real
        bound=2*(2+1/np.sqrt(2))**2*(r@b)
        assert 0<loss<=bound
        print("F1 exact colored perturbation loss %.8g <= %.8g"%(loss,bound))
def coeffs(i,x):
    R=-T(i)*x[0]+T(i-1)*x[1]
    S=-T(i+1)*x[1]+T(i)*x[2]
    L=T(i)*sum(x)
    assert np.allclose(S-R,L,atol=1e-13)
    coeff=[]
    for order in range(5):
        c=0
        for l in range(order+1):
            for m in range(order-l+1):
                k=order-l-m
                c+=np.linalg.matrix_power(-S,l)@np.linalg.matrix_power(L,m)@np.linalg.matrix_power(R,k)/(factorial(l)*factorial(m)*factorial(k))
        coeff.append(c)
    u=np.sqrt(3)/2*sum(x)*x[1]
    assert np.linalg.norm(coeff[1])<1.e-12
    assert np.linalg.norm(coeff[2]-1j*Z*u)<1.e-12
    assert np.linalg.norm(np.diag(coeff[3]))<1.e-12
    log4=coeff[4]-.5*coeff[2]@coeff[2]
    assert np.linalg.norm(log4-1j*log4[0,0].imag*Z)<1.e-11
    return u,log4[0,0].imag
def ex(g,a):
    v=np.sqrt((g*g.conj()).sum().real/2)*a
    return np.cos(v)*I+a*np.sinc(v/np.pi)*g
def test_gauge():
    x=rng.standard_normal(22)
    n=len(x)-2
    for i in range(n):
        coeffs(i,x[i:i+3])
    def gauge(a):
        v=I
        p=I
        u=w=0.
        for i in range(n):
            L=T(i)*sum(x[i:i+3])
            R=-T(i)*x[i]+T(i-1)*x[i+1]
            S=-T(i+1)*x[i+1]+T(i)*x[i+2]
            v=ex(L,a)@v
            p=ex(-S,a)@ex(L,a)@ex(R,a)@p
            du,dw=coeffs(i,x[i:i+3]);u+=du;w+=dw
        w0=-T(0)*x[0]+T(-1)*x[1]
        assert np.linalg.norm(ex(S,a)@p@ex(-w0,a)-v)<1e-12
        diag=np.exp(1j*(a*a*u+a**4*w))
        return np.linalg.norm(p-np.diag([diag,diag.conjugate()]))
    errors=np.array([gauge(a) for a in (.05,.025,.0125)])
    ratios=errors[:-1]/errors[1:]
    assert np.max(abs(ratios-8))<.3
    print("F3 gauge verified, cubic residual ratios %.5g %.5g"%tuple(ratios))
def test_readout():
    # Unit variance independent base windows with a deterministic slow trend.
    # Test the coherent phase for four normalized target settings.
    n=700
    m=4
    # Set many small pulses. Register phase differences are exact in this toy.
    eps=.05
    phase=np.sqrt(3)/2*n*eps**2
    errs=[]
    for variance in (.55,1.):
        X=rng.normal(0.,np.sqrt(variance),(640,n+2))
        A=np.zeros((len(X),m,2),complex)
        A[:,:,0]=1
        a=eps*np.sqrt(np.arange(m)/m)
        for i in range(n):
            th=X[:,i:i+3].sum(axis=1)[:,None]*a
            A=np.cos(th)[:,:,None]*A+np.sin(th)[:,:,None]*(A@T(i).T)
        alpha=phase*variance*np.arange(m)/m
        ideal=np.exp(1j*alpha)
        fid=np.mean(abs((A[:,:,0]@ideal.conj())/m)**2)
        errs.append(1-fid)
        assert 0<1-fid<.04
        assert np.max(abs(A[:,:,0].mean(axis=0)-ideal))<.1
    print('F3-F4 seeded Gaussian register phase losses %.7f %.7f'%tuple(errs))
    for m in [17,256,1025]:
        x=np.arange(m)/m
        for k in [0,1,m-2]:
            for a,b in [(.12,-.02),(.3,.22)]:
                v=np.exp(1j*(2*np.pi*k*x+a*x+b*x*x))
                p=abs(np.fft.fft(v)/m)**2
                r=((np.arange(m)-k+m//2)%m)-m//2
                assert np.max(p*r*r)<=(2+abs(a)+2*abs(b))**2/16
                assert p[k]>.9
    print('F4 Fourier phase residual and error tails passed')
if __name__=='__main__':
    check_noise()
    test_gauge()
    test_readout()
