"""Independent finite checks for F. No fitted coefficients."""
import numpy as np
from scipy.special import ai_zeros,expit
from scipy.linalg import eigvalsh
from scipy.integrate import quad
pi=np.pi
zeros=ai_zeros(3)[0]
airy=4**(2/3)*abs(zeros)
def finite(n):
    j=np.arange(n)
    d=j[:,None]-j[None,:]
    t=1/(d+np.eye(n))-np.eye(n)
    y=eigvalsh(pi*np.eye(n)-1j*t,subset_by_index=[0,min(n,3)-1])
    if n<10:
        np.testing.assert_allclose(y[0],pi-np.linalg.norm(t,ord=2),atol=3e-14)
        a=np.exp(1j*np.arange(n)**2)/np.sqrt(n)
        v=quad(lambda x:x*abs(a@np.exp(-2j*pi*x*j))**2,0,1,epsabs=1e-12)[0]
        assert abs(a.conj()@(pi*np.eye(n)-1j*t)@a-2*pi*v)<3e-13
    return y
print('F1/F9 Airy constants',np.round(airy,7))
print('N, gap; N*gap; two-term prediction; three residuals after subtracting 4L and dividing by W')
for n in (1,2,3,4,5,8,10,16,32,64,128,256,512,1024,1600):
    y=finite(n)
    if n==1:continue
    L=np.log(n)/(2*pi)
    W=L**(1/3)
    print('%4d %.10f %.7f %.7f'%(n,y[0],n*y[0],4*L+airy[0]*W), np.round((n*y-4*L)/W,5))
def quadline(f):return quad(f,-40,40,epsabs=1e-12,points=[0])[0]
# g(u) is unit Gaussian modulated by l. Fourier(h) and Fourier(j)
# are sums and differences of Gaussians with imaginary shifts.
for l in (-1.,0.,1.,3.):
    density=lambda x:np.exp(-(x-l)**2)/np.sqrt(pi)
    weight=lambda x:x/np.tanh(pi*x) if x else 1/pi
    delta=quadline(lambda x:density(x)*expit(-2*pi*x))
    kh=quadline(lambda x:weight(x)*4*density(x)*np.exp(.25)*np.cos(.5*(x-l))**2)
    qj=quadline(lambda x:weight(x)*4*density(x)*np.exp(.25)*np.sin(.5*(x-l))**2)
    qg=quadline(lambda x:weight(x)*density(x))
    n=65536
    t=np.arange(1,n)/n
    u=np.log(t/(1-t))
    f=np.zeros(n*16,dtype=complex)
    f[1:n]=pi**(-.25)*np.exp(-.5*u*u+1j*l*u)/np.sqrt(t*(1-t))
    mass=abs(np.fft.fft(f))**2/(len(f)*n)
    omega=2*pi*np.fft.fftfreq(len(f),d=1/n)
    err1=abs(mass[omega<0].sum()+mass[0]/2-delta)
    err2=abs(abs(omega)@mass-kh)
    assert err1<.001 and err2<.01 and abs(kh-4*qg-qj)<2
    print('F2-3 Gaussian, FFT errors %.7f %.7f, shift %.0f'%(err1,err2,l))
for m in (3,5,15,49,250):
    x=np.linspace(0,1,1001)
    y=x[:,None]+np.arange(-50,51)
    w=np.sinc(y)**(2*m)
    assert (abs(w.sum(1)-1)<=5*m*x+1e-14).all()
    assert ((w*(y<0)).sum(1)<=3*x+1e-14).all()
    assert ((w*abs(y)).sum(1)<=(1+1/np.sqrt(m))*x+1e-14).all()
print('F6 folded interpolation weights, 5005 grid checks with 101 aliases.')
