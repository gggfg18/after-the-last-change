"""Finite-dimensional checks for D/E. Quadrature and synthetic Gram matrices only."""
import numpy as np
from math import log,exp, pi
from scipy.integrate import quad
def circuit():
    rng=np.random.default_rng(836)
    for n in [3,8,25,61]:
        h=1.
        a=rng.normal(size=(n,n))/np.sqrt(n)
        m=np.eye(n)+a@a.T
        R=rng.normal(size=(n,n))
        Z=(R+R.T)/(200*n)
        projector=np.diag((np.arange(n)%3!=0)*1.)
        keep=projector@Z@projector
        g0=np.eye(n)*.25; g=g0+Z-keep
        q=m-.25*np.eye(n)+keep
        assert min(np.linalg.eigvalsh(g))>.125 and min(np.linalg.eigvalsh(q))>.5
        np.testing.assert_allclose(g+q,m+Z,atol=1e-12)
        assert .5*np.sum((np.linalg.eigvalsh(g)*4-1)-np.log(4*np.linalg.eigvalsh(g)))<=16*np.linalg.norm(Z-keep)**2
        T=np.triu(keep,1)+np.diag(np.diag(keep))/2
        ell=np.abs(T).sum(axis=1)*np.linalg.norm(T,1)
        r=np.minimum(8*ell,.05)
        U=T-np.diag(r)/2
        joint=np.block([[m-.25*np.eye(n),U.T],[U,np.diag(r)]])
        assert min(np.linalg.eigvalsh(joint))>-1e-12
        np.testing.assert_allclose(U+U.T+np.diag(r),keep,atol=1e-12)
        # Cross terms may be negative; average over conditional Gram matrices first.
        w=np.exp(-np.arange(n)/n)
        kernel=a@a.T*np.minimum.outer(w,w)
        blocks=[]
        for i in range(4):
            v=rng.normal(size=(n,3))+1j*rng.normal(size=(n,3))
            blocks.append(v@v.T.conj())
        energy=lambda p:np.real(np.sum(p*kernel))
        assert all(energy(v)>0 for v in blocks)
        np.testing.assert_allclose(energy(np.mean(blocks,axis=0)),np.mean(list(map(energy,blocks))))
        print("E dimension %d, auxiliary covariance floor %.5f, D triangular lower %.3g"%(n,np.linalg.eigvalsh(g)[0],max(0,min(np.linalg.eigvalsh(joint)))))
def shapes():
    # Arbitrary smooth (flat boundary) normalized shapes. Support lengths from 1e−3 to 1e3.
    for n in [5,22,180]:
        width=10.**np.linspace(-3,3,n)
        start=np.cumsum(width)-width
        v,wt=np.polynomial.legendre.leggauss(128)
        u=(v+1)/2
        wt/=2
        f=np.exp(-.15/u-.22/(1-u))
        df=f*(.15/u**2-.22/(1-u)**2)
        norm=wt@f**2
        e=(wt@df**2)/norm/width**2
        b=.1+np.sin(start)**2
        for gamma in [.25,1/3,.5,.75]:
            delta=(1+start[:,None]+width[:,None]*u)**(-gamma)
            mass=delta@(wt*f**2/norm)
            raw=np.sum(width*(delta**3@wt))
            assert sum(mass**3/np.sqrt(e))<=2*raw
            assert sum(mass**2*b**(1/3))<=(2*raw)**(2/3)*(b@e)**(1/3)
        print('D variable profiles',n,'cubic bounds OK')
def envelope():
    for c in [.01,.25,1.,7.]:
        for dur in [.001,.2,2.,6.]:
            def m(x):
                return ((x>c)&(x<c+dur))*1.+sum(np.exp(-abs(x-j))*np.minimum(1,dur/np.maximum(1e-14,abs(x-j)))**2 for j in [c,c+dur])
            for k in range(6):
                norm2=quad(lambda u: m(u)**2,k,k+1,points=[j for j in [c-dur,c,c+dur,c+2*dur] if k<j<k+1],epsabs=1e-10)[0]
                z=quad(lambda u:exp(-.4*abs(c+dur-u-k)),0,dur,points=[max(0,min(dur,c+dur-k))])[0]
                top=quad(lambda u:exp(-.4*abs(c+dur-u-k)),0,60,points=[max(0,c+dur-k)])[0]
                assert norm2<=100*z*top
    print('E weighted cut test: 96 intervals verified')
if __name__=='__main__':
    circuit(); shapes(); envelope()
