"""Checks for D1–D5 and E1–E6. All continuum assertions are proven in the text."""
from itertools import product
from math import pi,cos,sin
import numpy as np
from scipy.linalg import expm
from numpy.linalg import norm
rng=np.random.default_rng(724888)
def rand(d):return np.linalg.qr(rng.normal(size=(d,d))+1j*rng.normal(size=(d,d)))[0]
v=np.eye(5,dtype=complex);v=np.column_stack([v,1j*v])/np.sqrt(10)
for _ in range(64):
    z=np.exp(1j*rng.normal(size=v.shape[1])*4)*rng.integers(2,size=v.shape[1])
    assert abs((norm(v@z)**2+norm(v@z.conj())**2)/2-norm(v@abs(z))**2)<1e-11
assert abs((v.conj().T@v)[0,5])>.09
def prob(nodes):return sum(norm(x)**2 for x in nodes)
for d in range(2,8):
    I=np.eye(d,dtype=complex);P=np.diag((np.arange(d)%2).astype(float));Q=I-P;Z=P-Q
    V=rand(d)
    H=V@np.diag(np.linspace(0,1,d))@V.conj().T
    x=Q@rand(d)[:,0];x/=norm(x)
    t=.68;u=1.13
    for l in [3,12,120,500]:
        a=expm(-1j*t*(H+l*P))@x
        assert norm(P@a)**2<=np.vdot(x,H@x).real/l+1e-11
        b=P@expm(-1j*t*(H-l*P))@x
        for m in [2,20,100]:
            w=Q@expm(-1j*u*(H-m*P))@b
            assert norm(w)**2<=np.vdot(b,H@b).real/m+1e-11
            assert norm(w-np.exp(1j*m*u)*Q@expm(-1j*u*(H+m*Q))@b)<2e-11
    for l,m in [(1.,2.),(-1.,-2.)]:
        a=Q@expm(-1j*u*(H+m*P))@P@expm(-1j*t*(H+l*P))@x
        for n in [1,2,4,32,2048]:
            W=lambda h,k:np.linalg.matrix_power(expm(-1j*h*H/n)@(Q+np.exp(-1j*h*k/n)*P),n)
            y=Q@W(u,m)@P@W(t,l)@x
            if n==2048:assert norm(a-y)<.002
    for alpha in [.007,.15,.56,1.2,1.5707]:
        U=expm(-1j*2*alpha*(H-.5*I));B=Z@U
        for n in [1,2,3,7,18,66,1019]:
            A=np.linalg.matrix_power(B,n)
            assert norm(P@A-A@P,2)<=sin(alpha)+1e-10
        # Inclusion–exclusion for 4 possible intermediate dephasings.
        S=0
        for mask in product([0,1],repeat=4):
            rho=np.outer(x,x.conj())
            for k in mask:
                rho=U@rho@U.conj().T
                if k:rho=P@rho@P+Q@rho@Q
            S+=(-1)**(4-sum(mask))*2**sum(mask)*np.trace(P@U@rho@U.conj().T).real
        assert abs(S-norm(P@np.linalg.matrix_power(B,5)@x)**2)<1e-10
    U=expm(-1j*H)
    branch=np.column_stack([P@U@M@U@L@U@x for M,L in product([Q,P],repeat=2)])
    e=lambda z:norm(branch@z)**2-sum(z*norm(branch,axis=0)**2)
    eta=max(abs(e(np.array(z))) for z in product([0,1],repeat=4))
    assert abs(norm(P@np.linalg.matrix_power(U,3)@x)**2-norm(P@np.linalg.matrix_power(Z@U,3)@x)**2)<=6*eta+1e-10
    for h in [1,.2,.01]:
        assert norm(P@expm(-1j*h*H)@x)<=norm((expm(-1j*h*H)-I)@x)+1e-12
for n in [1,2,4,8,20,100,1000]:
    p=sin(pi/(2*n))**2
    mat=np.array([[1-p,p],[p,1-p]])
    q=np.linalg.matrix_power(mat,n)[1,0]
    assert abs(q-(1-cos(pi/n)**n)/2)<1e-12
    assert q<=1-(1-p)**n+1e-12
    print('n, end flip with all projections, no flip among all',n,q,(1-p)**n)
print('Conjugate phases, penalty bounds, pulsed products, branch inequalities and spectral arcs OK.')


def check_middle_deletion(theta):
    """E4. Compute each marginal from actual projective branches."""
    c,s=cos(theta),sin(theta)
    omega,x,y,z=np.eye(4,dtype=complex)
    U=np.column_stack((omega,c*x+s*y,-s*x+c*y,-z))
    Z=np.column_stack((x,omega,z,y))
    # The energies of x+iy and x-iy are theta and 2pi-theta.
    eigenvectors=np.column_stack((omega,(x+1j*y)/np.sqrt(2),(x-1j*y)/np.sqrt(2),z))
    H=eigenvectors@np.diag([0.,theta,2*pi-theta,pi])@eigenvectors.conj().T
    assert norm(expm(-1j*H)-U)<1e-12 and norm(H@omega)<1e-12
    assert np.linalg.eigvalsh(H).min()>-1e-12
    projections=[(np.eye(4)+a*Z)/2 for a in (-1,1)]
    triple=np.array([norm(r@U@q@U@p@omega)**2
                     for p,q,r in product(projections,repeat=3)]).reshape(2,2,2)
    def pair(u):
        return np.array([[norm(q@u@p@omega)**2 for q in projections]
                         for p in projections])
    def mismatch(a):
        return a[0,1]+a[1,0]
    direct=pair(U)
    end=pair(U@U)
    assert norm(triple.sum(axis=1)-end)<1e-12
    assert norm(triple.sum(axis=2)-direct)<1e-12
    assert abs(mismatch(direct)-(1-c)/2)<1e-12
    assert abs(mismatch(end)-s*s)<1e-12
    assert mismatch(end)>2*mismatch(direct)
    assert abs(mismatch(triple.sum(axis=0))-(1-c*cos(2*theta))/2)<1e-12
    return mismatch(direct),mismatch(triple.sum(axis=0))


for angle in [.1,.35,.6,1.4]:
    check_middle_deletion(angle)
assert np.allclose(check_middle_deletion(pi/3),(.25,.625))
print('E4: deletion of the middle position preserves both endpoints but not deletion of the first.')
