"""Two equal-energy solutions in the Einstein cylinder-symmetry example.
kappa=L=1, delayed pulse starts at d=2. Not an FLRW fit.
"""
import json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre
def pulse(x,k=0):
    v=np.maximum(0.0003,x)
    y=np.exp(-v-1/v)
    if k==0:return y
    if k==1:return y*(v**-2-1)
    return y*((v**-2-1)**2-2*v**-3)

def rule(N):
    x,w=roots_legendre(N)
    return (x+1)*.5,w*.5

def numerical(n=262144,d=2.,width=2048.):
    # Parseval for the Fourier convention in the text. A zero-padded finite window.
    step=width/n
    t=np.arange(n)*step-width/2
    F=pulse(-t-2); G=pulse(t-d)
    omega=np.fft.rfftfreq(n,d=step)*2*np.pi
    Q=lambda f,g: float(np.real(np.sum(omega*f.conjugate()*g))*step**2*2/(width*np.pi))
    f,g=[np.fft.rfft(h) for h in (F,G)]
    a=Q(f,f);b=Q(g,g);cross=Q(f,g);scale=-2*cross/b
    assert abs(a-b)<1e-12 and cross<0 and 0<scale<2
    assert abs(Q(f+g*scale,f+g*scale)-a)<1e-12
    return a,cross,scale

def test():
    d=2.;Q,C,b=numerical()
    lo=numerical(131072)
    assert max(abs(Q-lo[0]),abs(C-lo[1]),abs(b-lo[2]))<3e-7
    a0,c0,_=numerical(131072,width=1024.)
    Q,C=(4*Q-a0)/3,(4*C-c0)/3
    b=-2*C/Q
    # Independent transform-free kernel evaluation on the positive quadrant.
    u,w=rule(260)
    s=u/(1-u); A=pulse(s)*w/(1-u)**2
    c2=-A@(1/(s[:,None]+s[None,:]+d+2)**2)@A/np.pi**2
    assert abs(C-c2)<1e-10
    u=(np.arange(8192)+.5)/8192;w=np.full_like(u,1/8192);v=np.cos(u*np.pi)
    def F(x,b,k):return (-1)**k*pulse(-x-2,k)+b*pulse(x-d,k)
    maxerr=0.
    for t in [-4.,-1.,0.,2.5,3.,4.,6.]:
        for r in [.01,.7,1.5,3.,4.,7.]:
            y=t+r*v
            if t+r<=d:assert np.array_equal(F(y,b,0),F(y,0.,0))
            if t-r>=-2:assert not F(y,0.,0).any()
            residual=abs(w@((1-v*v)*F(y,b,2)-v*F(y,b,1)/r))
            maxerr=max(maxerr,residual)
    assert maxerr<1e-8
    return dict(Q=Q,cross=C,independent_cross=c2,amplitude=b,
                matter_energy=2*np.pi*(1-np.exp(-Q/2)),wave_residual=maxerr,
                axis_curvature_4=-float((b*pulse(2.,1))**2))
if __name__=='__main__':
    p=test()
    print(p)
    Path(__file__).with_name('pulse_check.json').write_text(json.dumps(p,indent=2),'utf8')
