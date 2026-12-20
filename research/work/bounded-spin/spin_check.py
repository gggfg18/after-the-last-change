"""Cross-check SR03, SR06 and SR10. Fourier modes use a half-grid shift."""
import numpy as np
from scipy.special import roots_hermitenorm, expit

def coeff(x):
    z=abs(x)-1
    y=np.clip(z,1e-9,1.-1e-9)
    return np.pi/4*np.sign(x)*expit(-1/y+1/(1-y))

def limit(size,width,order,m):
    x=(np.arange(size)-size//2)*width/size
    p=2*np.pi*(np.fft.fftfreq(size)*size+.5)/width
    b,w=roots_hermitenorm(order)
    w/=np.sqrt(2*np.pi)
    e=0.
    for s in [-1,1]:
        z=1-((p-2*s)/.8)**2
        psi=np.exp(-1/np.maximum(z,1e-10))
        psi/=np.linalg.norm(psi)
        assert np.all(psi[p*s<=0]==0)
        # Common Bloch phase drops from pointwise multiplication and densities.
        y=np.fft.fftshift(np.fft.ifft(psi,norm='ortho'))
        angle=coeff((x[None,:]+.8*b[:,None])/m)
        sin,cos=np.sin(angle),np.cos(angle)
        P0=w@(sin**2@np.abs(y)**2)
        def project(g):
            return np.fft.fft(np.fft.ifftshift(g*y,axes=1),axis=1,norm='ortho')
        sc,cc=project(sin),project(cos)
        wrong=np.where((p*s>0)[None,:],sc,cc)
        direct=w@np.sum(abs(wrong)**2,axis=1)
        zero=np.where((p>0)[None,:],cc+sc,cc-sc)/np.sqrt(2.)
        one=np.where((p>0)[None,:],cc-sc,-cc-sc)/np.sqrt(2.)
        alt=w@np.sum(abs((zero-s*one)/np.sqrt(2.))**2,axis=1)
        assert abs(alt-direct)<2e-13
        assert abs(w@np.sum(abs(zero)**2+abs(one)**2,axis=1)-1)<2e-13
        e+=.5*direct
    assert .5*P0<e<2/(1+1/np.sqrt(2))*P0
    return np.array([P0,e])

def main():
    print('M   initial flip   late mean error   ratio')
    for m in [1.,2.,4.,6.]:
        a=limit(4096,220.,96,m)
        b=limit(6144,330.,160,m)
        assert max(abs(a-b))<2e-5, (a,b)
        print('%d    %.6f      %.6f       %.6f'%(m,*b,b[1]/b[0]))
    # Check the two quadratures used in B3 plus a uniform reserve.
    rng=np.random.default_rng(537)
    for i in range(12):
        v,w=rng.normal(size=(2,13))
        C=lambda z: np.diag(np.abs(z)*np.sum(np.abs(z)))
        a=i/11
        K=4*(C(v)-np.outer(v,v))+C(w)-a*np.outer(w,w)
        assert np.linalg.eigvalsh(K)[0]>-1e-10
        np.testing.assert_allclose(K+4*np.outer(v,v)+a*np.outer(w,w),4*C(v)+C(w),atol=1e-12)
    p=np.linspace(-.8,.8,8193)
    den=np.exp(-2/np.maximum(1-(p/.8)**2,1e-10))
    phi=np.abs(np.exp(1j*np.outer([0.,1.,10.,200.,400.],p))@(den/np.sum(den)))
    print('linear coherence factor:',*[round(float(x),9) for x in phi])
    assert abs(phi[0]-1)<1e-12 and max(phi[-2:])<1e-6
    # SR12-16: a full-rank Gram matrix survives a small deleted interval.
    x=np.linspace(0,2*np.pi,1024,endpoint=False)
    mat=np.column_stack([np.cos(k*x) for k in range(6)])
    assert np.linalg.eigvalsh(mat[85:].T@mat[85:])[0]>100
    # Equal coupling eigenvalues are the only surviving matrix blocks.
    A=np.diag([-1.,-1.,0.,2.])
    K=rng.normal(size=(4,4));K=K+K.T
    comm=lambda x,y:x@y-y@x
    gap=np.subtract.outer(np.diag(A),np.diag(A))
    np.testing.assert_allclose(comm(comm(K,A),A),K*gap**2,atol=1e-12)
    # One displaced oscillator, zero uniform coupling, analytic coherence.
    t=np.arange(6)*2*np.pi
    dist=lambda u:np.exp(-.16*(1.-np.cos(u)))*np.abs(np.sin(.55*(1.-np.cos(u))))
    assert np.max(dist(t))<1e-10 and np.min(dist(t+np.pi))>.5
    print('Repeated oscillator contrast at returns and midway:',round(dist(t).max(),7),round(dist(t+np.pi).min(),7))
    print("Finite checks only. B is an independent Gaussian; no estimate of cosmological constants.")
if __name__=='__main__':
    main()
