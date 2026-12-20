"""Checks for E11-E15. A finite Fourier truncation checks identities,
not exact support or maximality of the limiting solution."""
import numpy as np

pi=np.pi
V=2*pi**2
theta=pi*np.arange(1,129)/129
U2=np.sin(3*theta)/np.sin(theta)
# Integrate the squared projector against the zonal harmonic at a pole.
for n in range(2,39):
    K=n*np.sin(n*theta)/np.sin(theta)/V
    at_pole=4*pi*pi/129*np.sum(np.sin(theta)**2*K*K*U2)
    assert abs(at_pole/3-n*n/(3*V))<2e-11
    assert np.max(np.abs(np.sin(n*(pi-theta))/np.sin(theta)
                         -(-1)**(n-1)*np.sin(n*theta)/np.sin(theta)))<4e-12
print('E11-E12: 37 spherical kernels and antipodal signs passed.')

# n=2 has basis 2 x_i/sqrt(V).  For Y_2=x^T D x, M=D/3.
D=np.diag([-1.,-1.,-1.,3.])/np.sqrt(V)
M=D/3
c2=4/(3*V)
assert abs(np.sum(M*M)-c2)<1e-14
I=np.eye(3)
for u in np.linspace(.1,2.9,25):
    x=np.array([np.sin(u),0,0,np.cos(u)])
    R=np.array([[np.cos(u),0,0,-np.sin(u)],[0,1,0,0],[0,0,1,0]])
    Y=x@D@x
    Hess=2*R@D@R.T-2*Y*I
    q=4*x@M@x/V
    grad=4*R@M@R.T/V
    assert abs(q-c2*Y)<1e-13
    assert abs(np.trace(Hess)+8*Y)<1e-13
    # Positive-frequency pair coefficient, with Q''=-16 Q.
    aa=-4*q
    ss=np.trace(grad)
    S00=.5*(aa+ss)+(3+8)*q/6
    Sij=grad-.5*I*(-aa+ss)+((-1+16-8)*I*q-c2*Hess)/6
    h=-2*c2/9
    d=3*(h+16*c2/12)/10
    assert abs(S00+2*q/3)<1e-13
    assert np.linalg.norm(Sij-h*Y*I-d*(Hess+8*Y*I/3))<1e-13
print('E14: 25 direct pair-stress calculations for the n=2 shell passed.')

L=pi/3
t=pi*np.arange(16384)/16384
u=(t-L)*(pi-t)
mask=u>.001
b=np.zeros_like(t)
b[mask]=np.exp(-1/u[mask])
# Use coefficients of the analytic derivative in the active interval.
F=np.zeros_like(t)
s=u[mask]
ds=pi+L-2*t[mask]
v1=ds/s**2
v2=-2/s**2-2*ds**2/s**3
v3=12*ds/s**3+6*ds**3/s**4
F[mask]=b[mask]*(v1**3+3*v1*v2+v3+4*v1)
f=np.fft.ifft(F)
assert np.max(abs(f[:2]))<1e-11
n=np.arange(2,257,dtype=float)
ids=n.astype(int)
coeff=f[ids]
rebuild=np.zeros_like(f)
rebuild[ids]=coeff
rebuild[-ids]=coeff.conj()
err=max(abs(np.fft.fft(rebuild).real-F))/max(abs(F))
assert err<1e-4
c=n*n/(3*V)
d=n*n*(n*n+1)/2
base=2*n*coeff/c
r=np.abs(base)*np.sqrt(c/2)
epsilon=.25/max(1.,np.sum(r*(1+d)),np.sum(2*n*r*d))
base*=epsilon
r*=epsilon
w=np.sum(r*(1+d))
Ep=np.sum(2*n*r*d)
E_target=2.
K=9
p=(E_target-Ep)/K
assert 0<p<1-w
# Explicit compressed density matrix. Each orthogonal shell complement
# contributes d_n-1 eigenvalues r_n, which are counted separately.
rho=np.diag(np.r_[1-w-p+r.sum(),r,p]).astype(complex)
rho[1:-1,0]=base*np.sqrt(c/2)
rho[0,1:-1]=rho[1:-1,0].conj()
assert np.linalg.eigvalsh(rho).min()>-1e-13
assert abs(np.trace(rho)+np.sum((d-1)*r)-1)<1e-13
assert abs(np.sum(np.diag(rho)[1:-1]*2*n*d)+p*K-E_target)<1e-13
assert np.max(abs(rho[1:-1,0]*np.sqrt(2/c)*c/(2*n)-epsilon*coeff))<1e-20
print('E13-E15: finite PSD state, unit trace, prescribed energy and pair coefficients passed.')
print('Relative profile error at Fourier cutoff 256: %.4g.'%err)
