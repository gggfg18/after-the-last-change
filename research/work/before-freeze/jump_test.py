"""BF33–42: finite matrices only. These are not representations of the timelike tube assumptions."""
import numpy as np
from numpy.testing import assert_allclose as close
from scipy.integrate import quad
from scipy.linalg import expm
gamma=1.8
L=np.zeros((3,3),complex);L[2,1]=gamma**.5
H=np.diag([0.,2.,2.]);A=L.conj().T@L
def norm2(v):return float(np.vdot(v,v).real)
assert not np.any(L@L)
for v in (np.array([1,0,0]),np.array([0,1,0]),np.array([1,1,1])/np.sqrt(3)):
    rho=np.outer(v,v.conj())
    x=L@rho@L.conj().T
    dissip=x-(rho@A+A@rho)/2
    close(dissip.diagonal(),[0,-gamma*abs(v[1])**2,gamma*abs(v[1])**2])
    close((H@dissip).trace(),0,atol=1e-13)
    for r in (0,1,2.5):
        Q=np.diag((np.diag(H)>=r).astype(float))
        assert (Q@x).trace().real<=gamma*np.sqrt((Q@rho).trace().real)+1e-12
    for t in (.1,1.,5.):
        V=lambda u:expm((-1j*H-A/2)*u)@v
        close(norm2(V(t)),1-abs(v[1])**2*(1-np.exp(-gamma*t)))
        close(norm2(V(t))+quad(lambda u:norm2(L@V(u)),0,t)[0],1.)
# Check the dark-state criterion for noncommuting H too.
for coupling in [0,.2,1.,3.]:
    B=np.array([[2.,coupling],[coupling,4.]])
    R=np.diag([0.,1.])
    G=-1j*B-R/2
    prob=norm2(expm(G*4000)@np.array([1.,0.]))
    close(prob, 1. if coupling==0 else 0., atol=1e-11)
    print("coupling=%.1f  survival(4000)=%.6f"%(coupling,prob))
# Scalar labels give nonzero instantaneous rates with zero state change.
I=np.eye(3)
close(I@rho@I-rho,0)
print("BF33–42: trace identity, equal-energy irreversible jump, scalar label and kernel criterion checked; no finite grid tests the QFT premise.")
