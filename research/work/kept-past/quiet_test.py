"""Autonomous nonlinear memory in a light cone.

Two incident null pulses with identical incoming stress pointwise.  Only
the second lobe's sign changes.  We solve the characteristic integral
equation on the overlap square, not a field with a prescribed source.
Numerical checks complement the analytic support and continuation proofs.
"""
import math
import numpy as np
from scipy.integrate import quad


def near(a, b, tol=3e-12):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def bump(t):
    """Smooth height 2. Plateau |t|<=5/16, zero |t|>=7/16."""
    z=(7-16*np.abs(t))/2
    mid=(0<z)&(z<1)
    y=z[mid]
    a=np.exp(-1/y)
    b=np.exp(-1/(1-y))
    v=np.where(z>=1,2.,0.)
    v[mid]=2*a/(a+b)
    der=np.zeros_like(z)
    der[mid]=(-16*np.sign(t[mid])*a*b/(a+b)**2)*(1/y**2+1/(1-y)**2)
    return v,der


def G(w):
    """G and G' for the fixed nonnegative potential lambda G(u)G(v)."""
    z=np.abs(w)-1
    m=z>0
    r=np.zeros_like(w)
    r[m]=1/z[m]
    v=np.where(m,np.exp(-r),0.)
    return v, np.sign(w)*v*r*r


def primitive(mid, axis):
    return np.cumsum(mid,axis=axis)-.5*mid


def solve(n, lam, sign):
    # Concentrate the quadrature in the four nonconstant flanks.
    edges=np.array([-16,-14,-4,-2,2,4,14,16])/16.
    counts=np.array([3,1,3,2,3,1,3])*(n//16)
    grid=np.concatenate([np.linspace(start,end,k,endpoint=False)
                         for start,end,k in zip(edges[:-1],edges[1:],counts)]+[edges[-1:]])
    h=np.diff(grid)
    a=grid[:-1]+.5*h
    hh=h[:,None]*h[None,:]
    l,dl=bump(a+9/16)
    r,dr=bump(a-9/16)
    p,dp=l+sign*r,dl+sign*dr
    q,dq=l+r,dl+dr
    near(dp**2,dq**2)
    near(p**2,q**2)
    near(np.array([dp,dq])@h,0.)
    gp,dgp=G(p)
    gq,dgq=G(q)
    C=(dgq@h)*(gq@h)/4
    leading=-lam/4*np.array([(dgp@h)*(gq@h),(gp@h)*(dgq@h)])
    near(leading,-lam*C*np.array([int(sign==1),1]))
    u,v=p[:,None],q[None,:]
    for _ in range(16):
        gu,dgu=G(u)
        gv,dgv=G(v)
        fu,fv=(-lam/4)*dgu*gv,(-lam/4)*gu*dgv
        U=p[:,None]+primitive(primitive(hh*fu,0),1)
        V=q[None,:]+primitive(primitive(hh*fv,0),1)
        residual=max(np.max(np.abs(U-u)),np.max(np.abs(V-v)))
        u,v=U,V
        if residual<1e-14:
            break
    assert residual<1e-14
    assert max(abs(u-p[:,None]).max(),abs(v-q[None,:]).max())<lam
    # The sources stay inside the incident overlap, away from its edges.
    active=(fu!=0)|(fv!=0)
    assert active.any()
    assert not np.any(active[abs(p)<.5,:])
    assert not np.any(active[:,abs(q)<.5])
    final=np.array([h@fu@h,h@fv@h])
    assert np.max(abs(final-leading))<=9*lam*lam
    plateau_norm=final@final/(lam*C)**2
    if sign==1:
        assert 1.62<plateau_norm<2.42
        near(final[0],final[1])
    else:
        assert .81<plateau_norm<1.22
    # Both outgoing null energies, including transmitted and reflected parts.
    R_u=dp+fu@h
    R_v=fv@h
    L_u=h@fu
    L_v=dq+h@fv
    in_e=np.array([dp**2,dq**2])@h
    out_e=np.array([R_u**2+R_v**2,L_u**2+L_v**2])@h
    near(out_e,in_e,1.e-7)
    return C,final,in_e,out_e,plateau_norm


def energy_obstruction():
    # Dirichlet annulus minimizer, radial Cauchy bound sharp on a single
    # slice. This does not say that it solves the spacetime field equation.
    for d in (1,2,3,4,6):
        sphere=2*math.pi**(d/2)/math.gamma(d/2)
        for t in (15,111,2001):
            inner,outer=t-4,t+4
            integral=quad(lambda x:x**(1-d),inner,outer)[0]
            exact=(math.log1p((outer-inner)/inner) if d==2 else
                   (outer**(2-d)-inner**(2-d))/(2-d))
            near(exact/integral,1.)
            cost=sphere/(2*integral)
            radial=quad(lambda x:sphere*x**(d-1)*(x**(1-d)/integral)**2/2,
                        inner,outer)[0]
            near(cost,radial)
            rel=cost*2*(outer-inner)/sphere
            assert inner**(d-1)*(1-1e-11)<=rel<=outer**(d-1)*(1+1e-11)
    # The analytic sweeping surfaces stay noncharacteristic.
    h=8.
    t=np.linspace(-h,h,2001)
    for delta in (.2,.02,.002):
        phi=np.hypot(h,delta)-np.hypot(t,delta)
        near(phi[[0,-1]],0.)
        assert np.max(abs(t/np.hypot(t,delta)))<1.
        assert h-delta<phi.max()<h
    print("Annular gradient costs in d=1,2,3,4,6 verified; timelike sweep geometry checked.")


def main():
    lam=1/2000
    C_lower=(5/(4*math.e))**2/4
    assert (4/math.e)**4+2*(3/math.e)**3<8
    assert 9*lam<C_lower/10
    rows=[]
    for n in (256,512,1024):
        pos=solve(n,lam,+1)
        rev=solve(n,lam,-1)
        near(pos[2],rev[2])
        for C,result,ein,eout,norm in (pos,rev):
            assert C>=C_lower
            print("n=%d C=%.9f terminal=(%.10g,%.10g) norm2/scaled=%.7f energy error=%.2g" %
                  (n,C,*result,norm,np.max(abs(eout-ein))))
        rows.append(np.r_[pos[1],rev[1]])
    assert np.max(abs(rows[-1]-rows[-2]))<5e-10
    assert np.max(abs(rows[-1]-rows[-2]))<np.max(abs(rows[-2]-rows[-3]))
    energy_obstruction()


if __name__=='__main__':
    main()
