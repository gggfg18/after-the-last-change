"""Chapter B finite consistency probes. The all-point estimates are analytic.
The new bulk history is integrated in z, with A derivatives up to order two.
The velocity check directly diagonalizes a 15-variable first-order symbol.
"""
from functools import lru_cache
from math import cosh, erfc, exp, log, pi, sinh, sqrt
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.linalg import block_diag, eigvalsh
from scipy.optimize import brentq

LAM, K, EPS, BETA, DAMP = .1, 4., 1.e-10, 8., 1.
U, R = sqrt(LAM), sqrt(2*LAM)


def curve(q):
    if q <= 0:
        return 1., 0., 0., 0., 0.
    l = -log(q)-K
    bulk = EPS*l*l*exp(-l*l)
    h = 2*l-2*l**3
    dh = l*l*(2-6*l*l)
    a = 1+BETA/3*(bulk-EPS*DAMP*sqrt(pi)/2*erfc(l))
    da = BETA/3*bulk*(DAMP+h)
    dda = BETA/3*bulk*(h*(DAMP+h)+dh)
    return a, da, dda, bulk, bulk*h


@lru_cache(None)
def base(z):
    f, y = cosh(U*z), cosh(R*z)
    df, dy = U*sinh(U*z), R*sinh(R*z)
    n = y/f
    dn = (dy-n*df)/f
    ddn = LAM*n-2*df*dn/f
    lap = f*f*((1-z*z)*ddn-3*z*dn)-f*df*(1-z*z)*dn
    rho = 3*f*f-6*z*f*df+LAM*(1-z*z)*(3-f*f)-1.5
    p = (2*lap/n-rho+3)/3
    v = 2/(n*(rho+p))
    dr = -10*LAM*z*f*f-2*LAM*(1-z*z)*df*f
    return f, df, n, dn, rho, p, v, dr


@lru_cache(None)
def solution(a):
    def rhs(z, state):
        f, df, y, dy, y2, dy2, _ = state
        f0, df0, _, _, rho, p, v0, dr = base(z)
        v = v0*(f0/f)**3
        dv = v*(-dr/(rho+p)+3*(df0/f0-df/f))
        g = LAM/f0
        return df, g*f*f, dy, 2*g*f*y, dy2, 2*g*(y*y+f*y2), (y/f)*dv
    out = solve_ivp(rhs, (0., 1.), [a, 0., 1., 0., 0., 0., 0.],
                    method='DOP853', max_step=.075, dense_output=True,
                    rtol=1.e-13, atol=1.e-14)
    assert out.success
    return out.sol


@lru_cache(None)
def profile(z, q):
    a, da, dda, bulk, dbulk = curve(q)
    f, df, y, dy, y2, _, integral = solution(a)(z)
    f0, _, _, _, _, _, v0, _ = base(z)
    n, v = y/f, v0*(f0/f)**3
    ndot = (y2/f-n*n)*da
    ddf, ddy = LAM*f*f/f0, 2*LAM*f*y/f0
    s = 1-z*z
    lf, ly = s*ddf-3*z*df, s*ddy-3*z*dy
    rho = 3*f*f+2*f*lf-3*s*df*df-1.5+3*da*da
    ra = 6*f*y+2*(y*lf+f*ly)-6*s*df*dy
    total = (ra+6*dda)/(3*n)-rho
    eta = n*(rho+total)*v-2-bulk*integral
    theta = -3*da
    beta = BETA*n
    damp = BETA*(DAMP-theta*n/2-ndot/n)
    assert damp > BETA*DAMP/2
    assert abs(theta+beta*dbulk/n+bulk*(BETA*ndot/n+theta*beta/2+damp))<1.e-18
    return np.array([n, rho, total, eta, v, theta, damp])


@lru_cache(None)
def energy0(v, eta):
    x = v/(1+eta/2)
    z = brentq(lambda z:base(z)[6]-x, 0., 1., xtol=3.e-15)
    _, _, _, _, rho, p, _, _ = base(z)
    return v*rho+eta**2/2, x*(rho+p)/2+eta


@lru_cache(None)
def corrections(v, q):
    if q <= 0:
        return 0., 0.
    z = brentq(lambda z:profile(z, q)[4]-v, 0., 1., xtol=3.e-15)
    n, rho, _, eta, *_ = profile(z, q)
    e0, t0 = energy0(v, eta)
    b = 1/n-t0
    return v*rho-e0-b*eta, b


def energy(v, sigma, q):
    eta = sigma+q*q
    r, b = corrections(v, q)
    return energy0(v, eta)[0]+r+b*eta


def diff(fn, val, step):
    return (8*(fn(val+step)-fn(val-step))-(fn(val+2*step)-fn(val-2*step)))/(12*step)


def bulk_symbol(z, q, vol, sigma, bulk, total, n, dz):
    # Integrate along z for background, then estimate the EOS derivatives
    # in independent material variables. The unreduced 7x7 longitudinal
    # symbol retains d_t log(beta0/T) explicitly to check its signs.
    x = np.array([vol, sigma, q])
    step = np.diag([1.e-4, 1.e-4, 2.e-5])
    h = np.zeros((3,3))
    for i,u in enumerate(step):
        for j,w in enumerate(step):
            h[i,j]=(energy(*(x+u+w))+energy(*(x-u-w))-
                    energy(*(x+u-w))-energy(*(x-u+w)))/(4*u[i]*w[j])
    assert min(eigvalsh(h))>.03
    t, beta0 = 1/n, BETA*n
    m = np.array([[total,1],[1,BETA]])
    bm = np.array([[-vol,0],[0,vol/t],[0,0]])
    bp = bm.copy()
    bp[1,0] = vol*bulk/t
    log_grad = np.array([dz[0]/dz[4]/n,0,0])-h[1,:]/t
    right = np.zeros((7,7))
    left = block_diag(np.eye(3), m, beta0, BETA)
    left[5,:3] = .5*bulk*beta0*log_grad
    right[:3,3:5] = bp
    right[3:5,:3] = bm.T@h/vol
    right[3,5:] = [1,1]
    right[5,3] = 1+.5*bulk*beta0
    right[6,3] = 2/3
    # h_q in the beta0/T derivative can be omitted: d_t delta q = 0.
    ev = np.linalg.eigvals(np.linalg.solve(left,right))
    r = bm.T@h@bp/vol
    r[0]+=np.array([1/beta0+.5*bulk+2/(3*BETA),0])-.5*bulk*log_grad@bp
    a = np.linalg.solve(m,r)
    disc = a.trace()**2-4*np.linalg.det(a)
    assert disc>1.e-5
    c1, c2 = np.sqrt((a.trace()+np.array([-1.,1.])*sqrt(disc))/2)
    assert 0<c1<c2<1 and 0<BETA/(2*BETA*(total*BETA-1))<1
    assert np.max(abs(ev.imag))<1.e-11
    assert np.max(abs(np.sort(ev.real)-[-c2,-c1,0,0,0,c1,c2]))<1.e-10


def history():
    count = 0
    signs = set()
    for ell in (.05, .3, .8, 1., 1.3, 1.6, 2.1, 2.8, 3.4):
        q = exp(-K-ell)
        a, da, dda, bulk, dbulk = curve(q)
        s = -1/ell
        assert abs(diff(lambda u:curve(exp(-K+1/u))[0],s,.001)-da)<1.e-12
        assert abs(diff(lambda u:curve(exp(-K+1/u))[1],s,.0002)-dda)<2.e-14
        for z in (.19, .4, .63, .87):
            n, rho, total, eta, v, th, damp = profile(z, q)
            signs.add(int(np.sign(th)))
            sigma = eta-q*q
            eqp = -diff(lambda x:energy(x, sigma, q),v,1.e-4)
            temp = diff(lambda x:energy(v,x,q),sigma,1.e-4)
            eq = diff(lambda x:energy(v,sigma,x),q,.004*q)
            assert abs(eqp+bulk-total)<1.e-10
            assert abs(n*temp-1)<1.e-10 and eq>q
            assert abs(energy(v,sigma,q)-v*rho)<1.e-12
            dz = diff(lambda u:profile(u, q),z,1.e-4)
            assert abs(dz[2]+(rho+total)*dz[0]/n)<1.e-10
            assert abs(dz[3]-n*(v*dz[1]+(rho+eqp)*dz[4]))<1.e-10
            # Direct divergence of the full entropy current in a comoving cell.
            def per_particle(u):
                nu, _, _, etau, vu, *_ = profile(z, u)
                return etau-u*u-BETA*nu**2*vu*curve(u)[3]**2/2
            dq = -ell*ell*q/n
            left = diff(per_particle,q,.004*q)*dq/n/v
            right = -eq*dq/v+damp*bulk*bulk
            assert abs(left-right)<3.e-6*right
            dotn = diff(lambda u:profile(z,exp(-K+1/u))[0],s,.001)
            assert abs(damp/BETA-DAMP+th*n/2+dotn/n)<1.e-11
            bulk_symbol(z,q,v,sigma,bulk,rho+total,n,dz)
            count += 1
    assert signs=={-1,1}
    print('B5-B7/B10: contraction and expansion, %d pressure, energy, entropy, damping and bulk symbol tests'%count)


def symbol():
    # Orthonormal basis of spatial symmetric traceless 3x3 matrices.
    st = [np.diag([1,-1,0])/sqrt(2),np.diag([1,1,-2])/sqrt(6)]
    for i,j in [(0,1),(0,2),(1,2)]:
        a=np.zeros((3,3))
        a[i,j]=a[j,i]=1/sqrt(2)
        st.append(a)
    rng = np.random.default_rng(617)
    speeds=[]
    for z in np.linspace(0.,1.,23):
        _, _, n, dn, rho, p, v, dr = base(z)
        w, t = rho+p, 1/n
        d = -(w*dn/n)/dr if z else w/(2*(5+LAM))
        h = w*d/v
        Kmat = np.array([[h,-v*h/2,0],[-v*h/2,1+v*v*h/4,0],[0,0,2*t]])/v
        coupling = np.array([[-v,0],[0,v/t],[0,0]])
        for beta0 in (BETA, BETA*n):
            m = np.array([[w,1.],[1.,BETA]])
            mass = block_diag(Kmat,m,m,m,beta0,BETA*np.eye(5))
            r = coupling.T@Kmat@coupling
            r[0,0]+=1/beta0+2/(3*BETA)
            assert np.max(np.abs(r-np.array([[w*d+1/beta0+2/(3*BETA),d],[d,(2/t+d)/w]])))<2.e-15
            assert eigvalsh(m-r).min()>.8
            al, ah = np.sqrt(eigvalsh(r,m))
            at = sqrt(BETA/(2*BETA*(w*BETA-1)))
            for _ in range(4):
                e = rng.normal(size=3)
                e/=np.linalg.norm(e)
                mat = np.zeros((15,15))
                for i in range(3):
                    k = 3+2*i
                    mat[:3,k:k+2] = e[i]*Kmat@coupling
                    mat[k,9]=e[i]
                    mat[k,10:]=[(a@e)[i] for a in st]
                ev = eigvalsh(mat+mat.T,mass)
                pos = [al, ah, at, at]
                assert np.max(abs(ev-np.sort([0.]*7+pos+[-x for x in pos])))<2.e-13
                speeds.append(max(abs(ev)))
    assert max(speeds)<1
    print('B8-B9: %d full symbols, 15 modes each, maximum sampled speed %.8f'%(len(speeds),max(speeds)))


def equator(eps):
    # Closed calculation at z=0 (no numerical derivatives or inverse EOS).
    l=2.8
    q=exp(-K-l)
    bulk=eps*l*l*exp(-l*l)
    h=2*l-2*l**3
    dh=l*l*(2-6*l*l)
    ddh=l*l*(4*l-24*l**3)
    a=1+BETA/3*(bulk-eps*DAMP*sqrt(pi)/2*erfc(l))
    da=BETA/3*bulk*(DAMP+h)
    dda=BETA/3*bulk*(h*(DAMP+h)+dh)
    ddda=BETA/3*bulk*(h*h*(DAMP+h)+(DAMP+3*h)*dh+ddh)
    v=1/(1+LAM)/a**3
    eta=2*v*(a+LAM*a*a+dda)-2
    etadot=2*v*(da*(1+2*LAM*a)+ddda-3*(a+LAM*a*a+dda)*da/a)
    eq=a*(2+etadot/(q*q*l*l))-3*v*bulk*da/(q*q*l*l*a)

    production=eq*q*q*l*l*a/v+BETA*(DAMP+2.5*da/a)*bulk*bulk
    return eq, production


def memory():
    a = quad(lambda u:6*exp(u-1/(u*u))/(-u)**3,-np.inf,0.)[0]
    assert a>0
    f = lambda u:curve(exp(-K+1/u))[1]
    b = quad(lambda u:exp(u)*3*f(u)/(BETA*EPS),-np.inf,0.,epsabs=2.e-12)[0]
    assert abs(b)<1.e-11
    for ell in np.linspace(.001,60.,1001):
        # Sufficient bound on G^2/J_r given n E_q/(q Nhat) >= 1/2.
        ratio = 72*EPS**2*ell**4*exp(-2*ell**2+2*ell+2*K)
        assert ratio<1
    print('B3-B5: scaled memory for monotone history %.8f, signed cancellation <1e-11'%a)


if __name__=='__main__':
    ok, bad = equator(EPS), equator(1.e-7)
    assert ok[0]>1.99 and ok[1]>2.e-5 and bad[0]<-.84 and bad[1]<-9.e-6
    print('B6-B7: equatorial E_q/q for small and rejected amplitudes %.8f, %.8f'%(ok[0],bad[0]))
    memory()
    history()
    symbol()
