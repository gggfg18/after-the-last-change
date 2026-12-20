"""Finite algebra checks for A. Uses no equations or test functions imported from B.
Compare the covariant definition, a boosted finite decomposition, its measured
quadratic term and elimination at arbitrary orientations. Not a PDE proof.
"""
import numpy as np

rng=np.random.default_rng(533804)
eta=np.diag([-1.,1.,1.,1.])
ey=np.array([1.,0.,0.,0.])
I3=np.eye(3)


def near(a,b,tol=2.e-11):
    err=np.max(np.abs(np.array(a)-np.array(b)))
    assert err<tol*(1.+np.max(np.abs(np.array(b)))),(err,a,b)
    return err


def stf(a):
    return (a+a.T)/2-np.trace(a)*I3/3


def boost(v):
    g=1/np.sqrt(1-v@v)
    A=np.eye(4)
    A[0,0]=g
    A[1:,0]=A[0,1:]=g*v
    A[1:,1:]+=g*g/(1+g)*np.outer(v,v)
    near(A.T@eta@A,eta)
    return A


def matrices(H,V,T,W,beta):
    b0,b1,b2=beta
    M=np.array([[W,1.],[1.,b1]])
    R=np.array([[V*H[0,0]+1/b0+2/(3*b2),-V*H[0,1]/T],
                [-V*H[0,1]/T,V*H[1,1]/T**2]])
    return M-R,M-np.diag([1/(2*b2),0.])


def quadratic(thermo,z):
    V,T,W,H,beta=thermo
    x,v,q,p,s=z
    b0,b1,b2=beta
    # Quadratic current in reference orthonormal coordinates.
    a=H@x
    j0=(x@a/V+W*(v@v)+b0*p*p+b1*(q@q)+b2*np.sum(s*s))/2+v@q
    return np.r_[j0,(-a[0]+p)*v+a[1]*q/T+s@v]


def finite(thermo,z,L,A,step):
    V0,T0,W0,H,refbeta=thermo
    # Nonzero entropy reference, in general not a cold or pressureless state.
    p0=.43
    sigma0=.27
    E0=V0*(W0-p0)
    mu0=V0*W0-T0*sigma0
    d,v,Q,bulk,shear=[p*step for p in z]
    # Use a changing transport coefficient and a strict local quadratic EOS.
    beta=refbeta*np.exp(.23*d[:3])
    V=V0+d[0]
    sigma=sigma0+d[1]
    E=E0-p0*d[0]+T0*d[1]+.5*d@H@d
    P=p0-(H@d)[0]
    T=T0+(H@d)[1]
    W=E/V+P
    assert V>0 and T>0 and W>0
    # A maps Y-frame components to non-orthonormal coordinates.
    inv=np.linalg.inv(A)
    g=inv.T@eta@inv
    gi=A@eta@A.T
    Y=A[:,0]
    X=L*Y
    C=A@boost(v)
    U=C[:,0]
    Q4=C[:,1:]@Q
    pi=C[:,1:]@shear@C[:,1:].T
    near(U@g@Q4,0.)
    near(U@g@pi,np.zeros(4))
    near(np.trace(g@pi),0.)
    near(-X@g@X,L*L)
    # Form the tensors and current in the arbitrary coordinate basis first.
    b0,b1,b2=beta
    BB=b0*bulk**2+b1*(Q4@g@Q4)+b2*np.trace(pi@g@pi@g)
    uu=np.outer(U,U)
    tt=W*uu+P*gi+np.outer(U,Q4)+np.outer(Q4,U)+bulk*(gi+uu)+pi
    S=sigma*U/V+Q4/T-BB*U/(2*T)
    J=-tt@g@X+p0*X-L*(mu0*U/V+T0*S)
    # Compare with A3, term by term.
    B=(mu0+T0*sigma)/V
    gamma=1/np.sqrt(1-v@v)
    right=((W*gamma-B)*U-(P-p0)*Y+(gamma-T0/T)*Q4
           -(Q4@g@Y)*U+bulk*(gamma*U-Y)-pi@g@Y+T0*BB*U/(2*T))
    near(J/L,right)
    return inv@J/L


def project(thermo,z,e):
    V,T,W,H,beta=thermo
    x,v,q,p,s=z
    b0,b1,b2=beta
    h=np.zeros(len(x))
    h[0],h[1]=-e@v,e@q/T
    a=V*h
    d=(e@v)/b0
    f=stf(np.outer(e,v))/b2
    near(np.sum(f*f)*b2**2,(v@v)/2+(e@v)**2/6)
    longitudinal,transverse=matrices(H,V,T,W,beta)
    pair=np.column_stack((v,q))
    par=e@pair
    perp=pair-np.outer(e,par)
    reduced=(par@longitudinal@par+np.sum((perp@transverse)*perp))/2
    penalty=((x-a)@H@(x-a)/V+b0*(p-d)**2+b2*np.sum((s-f)**2))/2
    j=quadratic(thermo,z)
    near(j[0]-e@j[1:],reduced+penalty)
    z0=(a,v,q,d,f)
    jmin=quadratic(thermo,z0)
    near(jmin[0]-e@jmin[1:],reduced)
    return reduced


def run():
    pp=0
    err=0.
    # 1, 2 and 4 reacting coordinates with off-diagonal heat couplings.
    for dim in (3,4,6):
        for _ in range(32):
            H=rng.normal(size=(dim,dim))
            H=.23*np.eye(dim)+.18*(H.T@H)/dim
            V,T,W=rng.uniform([.8,1.1,3.7],[1.1,1.5,5.3])
            beta=rng.uniform(5.,9.,size=3)
            values=(V,T,W,H,beta)
            e=rng.normal(size=3)
            e/=np.linalg.norm(e)
            L=rng.uniform(.62,1.9)
            A=np.eye(4)+.12*rng.normal(size=(4,4))
            x=rng.uniform(-.4,.4,size=dim)
            v=rng.uniform(-.3,.3,size=3)
            q=rng.uniform(-.5,.5,size=3)
            bulk=rng.uniform(-.4,.4)
            shear=stf(rng.uniform(-.4,.4,size=(3,3)))
            z=x,v,q,bulk,shear
            K,B=matrices(H,V,T,W,beta)
            assert np.linalg.eigvalsh(K)[0]>.1
            assert np.linalg.eigvalsh(B-K)[0]>0
            near(finite(values,z,L,A,0.),np.zeros(4))
            finite(values,z,L,A,1.)
            # Richardson combination removes the leading even fourth-order term.
            def centered(h):
                y=finite(values,z,L,A,h)+finite(values,z,L,A,-h)
                return y/(2*h*h)
            observed=(4*centered(.002)-centered(.004))/3
            expected=quadratic(values,z)
            err=max(err,near(observed,expected,1.e-8))
            assert expected[0]>np.linalg.norm(expected[1:])
            assert project(values,z,e)>0
            # Recover the heat/velocity cross coefficient by polarization.
            zq=(0*x,v,q,0.,0*shear)
            qv=quadratic(values,zq)[0]
            near(qv-quadratic(values,(0*x,v,0*q,0.,0*shear))[0]
                 -quadratic(values,(0*x,0*v,q,0.,0*shear))[0],v@q)
            # At the Schur threshold there is an exact null direction.
            # Vary beta_1 alone to probe both signs along its minimizing data.
            bcrit=beta[1]-K[1,1]+K[0,1]**2/K[0,0]
            for change in [-.05,0.,.05]:
                bp=beta.copy()
                bp[1]=bcrit+change
                assert bp[1]>0
                zm=(x,-K[0,1]/K[0,0]*e,e,bulk,shear)
                near(project((V,T,W,H,bp),zm,e),change/2)
            pp+=1
    print('A3-A4: %d finite coordinate changes and coupled Hessians, %d strict/null/indefinite Schur tests'%(pp,3*pp))
    print('A4: maximum sampled absolute quadratic coefficient error %.3e'%err)


if __name__=='__main__':
    run()
