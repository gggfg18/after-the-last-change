"""Finite checks of H's thermal comparison. NumPy only.

Fourier convention exp(-ikx), m(k)^2=k/(1-exp(-2*pi*k)).
These tests use a periodic box and two smooth profiles with negligible tails
at its ends. The matrices of the squeeze are exact on a sampled cell.
No time-ordered interaction or continuum limit is inferred from the FFT.
"""
import numpy as np
from math import pi

C=(2*pi)**-.5
L=96.
N=2048
dx=L/N
x=(np.arange(N)+.5)*dx

def symbol(k):
    # Use reflection for negative k, avoiding an overflowing exponential.
    q=np.abs(k)
    ans=np.full_like(q,C)
    nz=q>0
    ans[nz]=np.sqrt(q[nz]/(-np.expm1(-2*pi*q[nz])))
    return ans*np.exp(pi*np.minimum(k,0.))

def horizon(x,age):
    # Smooth decreasing positive K. Y(0)=0, Y'=K.
    r=(40.-age)/7.
    s=r-x/7.
    K=1.+.42/(1.+np.exp(-s))
    Y=x+.42*7.*(np.logaddexp(0.,r)-np.logaddexp(0.,s))
    return Y,K

def profiles(x):
    b=(x[:,None]-[45.,50.])/[7.,9.]
    phase=b*[1.9,2.4]+[.2,-.6]
    env=np.exp(-b*b)
    g=env*np.cos(phase)
    dg=env*(-2*b*np.cos(phase)-[1.9,2.4]*np.sin(phase))/[7.,9.]
    return g,dg

def thermal(age):
    Y,K=horizon(x,age)
    length,_=horizon(L,age)
    # Integrate on the uniform y grid. Evaluate the Fourier series back on Y(x).
    y=np.arange(N)*length/N
    u=L*y/length
    for _ in range(7):
        v,h=horizon(u,age)
        u-=(v-y)/h
    v,h=horizon(u,age)
    assert np.max(abs(v-y))<1e-12
    f,df=profiles(u)
    F=np.fft.fft(f,axis=0)/N
    dF=np.fft.fft(df/h[:,None],axis=0)/N
    k=2*pi*np.fft.fftfreq(N,length/N)
    m=symbol(k)
    q=k!=0
    ell=np.full(k.shape,-1j*C*pi/2,complex)
    ell[q]=(m[q]-C)/(1j*k[q])
    odd=(m-symbol(-k))/2
    primitive=np.full_like(k,-C*pi/2)
    primitive[q]=-odd[q]/k[q]
    # Infinite-symbol identity tested against independently differentiated profiles.
    err=np.max(abs((m-C)[:,None]*F-ell[:,None]*dF))
    assert err<1e-10
    sel=np.abs(k)<12.
    phase=np.exp(1j*Y[:,None]*k[sel])
    def interpolate(mult,data):
        return phase@(mult[sel,None]*data[sel])
    root=np.sqrt(K)[:,None]
    V=root*interpolate(m,F)
    g,dg=profiles(x)
    test=root*(C*g+interpolate(ell,dF))
    np.testing.assert_allclose(test,V,atol=2e-10,rtol=0)
    P=interpolate(primitive,F)
    assert np.max(abs(P.imag))<2e-11
    rates=K[:,None]*interpolate(1j*k*primitive,F)
    np.testing.assert_allclose(rates.real,root*V.imag,rtol=0,atol=2e-11)
    np.testing.assert_allclose(dx*np.sum(root*V.imag,axis=0),0,atol=1e-9)
    # In this normalization the imaginary part is -1/2 times the oriented area.
    gram=dx*(V.conj().T@V)
    area=-.5*dx*(g.T@dg)
    assert abs(area[0,1])>.05
    np.testing.assert_allclose(gram.imag,area,atol=1e-9,rtol=0)
    even=np.full_like(k,C*C)
    even[q]=k[q]/(2*np.tanh(pi*k[q]))
    expected=length*(F.conj().T@(even[:,None]*F)).real
    np.testing.assert_allclose(gram.real,expected,atol=1e-9,rtol=0)
    # Smooth frequency regularization converges to the derivative cost in y.
    budget=dx*np.sum(dg*dg/K[:,None],axis=0)
    Es=[]
    for sigma in (.8,.25,.06,0):
        multiplier=k*k*np.exp(-(sigma*k)**2)
        energy=2*length*np.sum(multiplier[k>0,None]*abs(F[k>0])**2,axis=0)
        Es.append(energy)
    assert np.all(np.diff(Es,axis=0)>0)
    np.testing.assert_allclose(Es[-1],budget,atol=2e-10,rtol=0)
    # |m-c| <= |k| on the sampled frequencies, including high-frequency tail.
    assert np.max(abs(ell))<1.
    residual=dx*np.sum(abs(V-root*C*g)**2,axis=0)
    assert np.all(residual<=budget)
    print('thermal age %2d: Im W01 %.8f, total primitive %.8f, y cost %.8f' %
          (age,gram.imag[0,1],abs(np.sum(root*V.imag)*dx),budget[0]))
    return root[:,0],V,P.real

def squeeze():
    a,X,P=thermal(0)
    b,Y,Q=thermal(15)
    Z=np.empty_like(Y)
    g,dg=profiles(x)
    cells=32
    hs=0.
    bound=0.
    logf=0.
    c=0
    # Partial sums record the same endpoints although parts of each cell differ.
    for J in np.split(np.arange(N),cells):
        u,v=a[J],b[J]
        n=len(J)
        I=np.eye(n)
        T=I+np.outer(u-v,v)/(v@v)
        U=I-np.outer(v,u-v)/(u@v)
        np.testing.assert_allclose(T@v,u,rtol=0,atol=1e-13)
        np.testing.assert_allclose(T.T@U,I,rtol=0,atol=2e-13)
        Z[J]=T@Y[J].real+1j*(U@Y[J].imag)
        h=np.sum((T-I)**2)
        hs+=h
        np.testing.assert_allclose(h,((u-v)@(u-v))/(v@v),atol=1e-14)
        # Real residual of transforming the slowly varying leading piece.
        avg=(v*v)@g[J]/(v@v)
        err=T@(v[:,None]*g[J])-u[:,None]*g[J]
        np.testing.assert_allclose(err,(u-v)[:,None]*(avg-g[J]),atol=1e-13)
        assert np.all(np.sum(err**2,axis=0) <=
            np.sum((u-v)**2)*n*np.sum(np.diff(g[J],axis=0)**2,axis=0)+1e-14)
        # Primitive correction is exactly zero at the cell endpoint.
        w=u[:,None]*Z[J].imag-v[:,None]*Y[J].imag
        partial=dx*np.cumsum(w,axis=0)
        assert np.max(abs(partial[-1]))<1e-13
        assert np.all(np.max(abs(partial),axis=0)<=
            2*dx*np.linalg.norm(u-v)*np.linalg.norm(Y[J].imag,axis=0)+1e-14)
        # Vacuum overlap by covariance determinants and independent singular values.
        sv=np.linalg.svd(T,compute_uv=False)
        c+=int(np.count_nonzero(abs(sv-1)>1e-11))
        gram=T@T.T
        lf=.5*np.linalg.slogdet(T)[1]-.5*np.linalg.slogdet((I+gram)/2)[1]
        other=-.5*np.sum(np.log((sv+1/sv)/2))
        assert abs(lf-other)<3.e-13
        logf+=lf
        bound+=h/(2*sv.min())
    assert c<=2*cells and 0< -2*logf <= bound
    np.testing.assert_allclose((Z.conj().T@Z).imag,(Y.conj().T@Y).imag,atol=1e-11)
    # Relative phase identity, independently checked by spectral integration by parts.
    phase=dx*np.imag(np.sum(X.conj()*Z,axis=0))
    x0=X.real-C*a[:,None]*g
    z0=Z.real-C*a[:,None]*g
    raw=dx*np.sum(x0*Z.imag-X.imag*z0,axis=0)
    raw+=C*dx*np.sum(g*(a[:,None]*Z.imag-b[:,None]*Y.imag),axis=0)
    raw-=C*dx*np.sum(dg*(Q-P),axis=0)
    np.testing.assert_allclose(phase,raw,atol=1e-9,rtol=0)
    print('squeeze: %d cells, HS^2 %.9f, vacuum overlap %.9f, phase %.9f' %
          (cells,hs,np.exp(logf),phase[0]))

if __name__=='__main__':
    squeeze()
