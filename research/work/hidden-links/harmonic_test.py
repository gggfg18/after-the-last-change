"""Finite checks for the hidden harmonic kernels. Run python -B -W error.

Unit S^3 in C^2 with normalized surface measure. K0=U_ell(x.y)/(ell+1).
L=Re(det(z,w)^(2r)*(z.w)^(ell-2r)), r=floor(ell/2), with the complex
bilinear dot (no conjugation). K=K0+epsilon*L.  The estimates below check
selected finite degrees; the universal criteria need the algebraic proof.
No random data are read. NumPy is the only non-standard dependency.
"""
from math import comb, factorial, pi, sqrt
from itertools import product
import numpy as np


SEED = 390412
DEGREES = tuple(range(4, 10))
errors = {}


def check(name, a, b, tol=2.e-10):
    err = float(np.max(np.abs(np.asarray(a)-np.asarray(b))/(1+np.abs(b))))
    assert err < tol, (name, err, tol)
    errors[name] = max(err, errors.get(name, 0.), err)


def exponents(d):
    return [(i,j,k,d-i-j-k) for i in range(d+1)
            for j in range(d-i+1) for k in range(d-i-j+1)]


def harmonics(d):
    # Ambient monomials v_alpha=sqrt(d!/alpha!)*x^alpha. The columns of H
    # span the nullspace of the 4D Laplacian in these normalized coordinates.
    deg = exponents(d)
    idx = {a:i for i,a in enumerate(deg)}
    lower = exponents(d-2)
    T = np.zeros((len(lower),len(deg)))
    for i,b in enumerate(lower):
        for j in range(4):
            a = list(b)
            a[j] += 2
            T[i,idx[tuple(a)]] = sqrt(d*(d-1)*a[j]*(a[j]-1))
    H = np.linalg.qr(T.T,mode="complete")[0][:,len(lower):]
    assert H.shape[1] == (d+1)**2
    check("Laplace", T@H, 0.)
    scale = np.array([sqrt(factorial(d)/np.prod([factorial(j) for j in a]))
                      for a in deg])
    powers = np.array(deg)

    def v(x):
        return np.prod(np.asarray(x)[...,None,:]**powers,axis=-1)*scale

    # Complex coefficient rows for a_k=sqrt(C(d,k))*z1^(d-k)*z2^k.
    B = np.zeros((d+1,len(deg)),complex)
    for k in range(d+1):
        for i,j in product(range(d-k+1),range(k+1)):
            col = idx[(d-k-i,i,k-j,j)]
            B[k,col] = sqrt(comb(d,k))*comb(d-k,i)*comb(k,j)*(1j)**(i+j)/scale[col]
    check("holomorphic",T@B.T,0.)
    check("orthogonal", B@B.conj().T/2**d,np.eye(d+1))
    check("bilinear", B@B.T/2**d,0.)
    return v,H,B


def perturbation(d, B, H):
    # Expand det^(2r) directly with the binomial coefficients. For odd d
    # the two terms arise from multiplication by z1*w1 + z2*w2.
    n = 2*(d//2)
    J = np.zeros((d+1,d+1))
    for k in range(n+1):
        for off in range(d-n+1):
            p,q = k+off,n-k+off
            J[p,q] += (-1)**k*comb(n,k)/sqrt(comb(d,p)*comb(d,q))
    check("J-symmetric",J,J.T)
    check("J-norm",np.linalg.norm(J,2),1.)
    if d%2:
        M = J[:,::-1]
        check("odd-reversal",M,M.T)
        positive = np.sqrt([float(comb(d,k)) for k in range(d+1)])
        check("odd-weights",abs(M)@positive,positive)
    L = (B.T@J@B).real
    M = H.T@L@H
    check("same-degree",H@M@H.T/2**d,L/2**d)
    lam = np.linalg.eigvalsh(M)
    check("extreme",lam[[0,-1]]/2**(d-1),[-1.,1.])
    # Independent spectral test in a probability-orthonormal basis.
    # On real and imaginary holomorphic rows the operator L acts with
    # +/-J/(2(d+1)); it vanishes on the orthogonal complement.
    eigen = np.linalg.eigvalsh(J)
    joint = np.r_[eigen,-eigen,np.zeros((d+1)**2-2*(d+1))]
    check("spectrum",lam/2**(d-1),np.sort(joint))
    return M


def forms(d,H,M):
    c = 2**d/(d+1)
    I = np.eye(M.shape[0])
    limit = 2/(d+1)
    for sign in (-1,1):
        for mult in (0.,.5,1.,1.01):
            q = I+sign*mult*limit*M/c
            lo = np.linalg.eigvalsh(q)[0]
            check("PSD-edge",lo,1-mult)
            if mult == 1.01:
                assert lo < -.0099
    # Real feature maps N=v(x) @ basis for two interior perturbations
    # and the unperturbed kernel, all in the same ambient dimension.
    return [(eps,H@np.linalg.cholesky(c*I+eps*M))
            for eps in (0.,-.43*limit,.67*limit)]


def kernel(d,x,y,eps):
    # Real coordinates are interleaved: (Re z1, Im z1, Re z2, Im z2).
    dot = x @ y.T
    u0,u1 = np.ones_like(dot),2*dot
    for _ in range(2,d+1):
        u0,u1 = u1,2*dot*u1-u0
    z = x[:,::2]+1j*x[:,1::2]
    w = y[:,::2]+1j*y[:,1::2]
    det = np.outer(z[:,0],w[:,1])-np.outer(z[:,1],w[:,0])
    L = det**(2*(d//2))
    if d%2:
        L *= z@w.T
    return u1/(d+1)+eps*L.real


def circle(x,u,t):
    return np.cos(t)[:,None]*x + np.sin(t)[:,None]*u


def jets(d,N,order):
    # Exact harmonic bandwidth along great circles is d. Scaled derivatives
    # mean d^(-i) times the i-th derivative. No derivative is taken by
    # finite differencing the nearly equal kernels near the diagonal.
    coeff = np.fft.fft(N,axis=0)/len(N)
    freq = np.rint(np.fft.fftfreq(len(N))*len(N))
    keep = (abs(freq)<=d)&((freq-d)%2==0)
    check("band",coeff[~keep],0.)
    return [np.fft.ifft((1j*freq[:,None]/d)**j*coeff*len(N),
                          axis=0).real for j in range(order+1)]


def reconstruct(d,vals,expected):
    # Input is the full r-jet Gram along the circle at every sample,
    # including mixed products. Only diagonal data are supplied here.
    r = d//2
    C = {(i,j):np.einsum("ij,ij->i",vals[i],vals[j])
         for i in range(r+1) for j in range(r+1)}
    n = len(C[0,0])
    freq = np.rint(np.fft.fftfreq(n)*n)

    def deriv(a):
        return np.fft.ifft(1j*freq/d*np.fft.fft(a)).real

    # Diagonal products have bandwidth 2d. The derivative along that
    # diagonal is the sum of derivatives in the two input arguments.
    for j in range(r+1,d+1):
        for i in range(d-j+1):
            a = deriv(C[i,j-1])
            if i == j-1:
                C[i,j] = a/2
            else:
                C[i,j] = a-C[i+1,j-1]
    # C[0,k](s)=sum_nu (i*nu/d)^k c_nu(s), in lag coordinates t-s.
    nu = np.arange(-d,d+1,2)
    V = (1j*nu[None,:]/d)**np.arange(d+1)[:,None]
    coeff = np.linalg.solve(V,np.stack([C[0,j] for j in range(d+1)]))
    t = 2*pi*np.arange(n)/n
    lag = t[None,:]-t[:,None]
    est = np.einsum("ki,kij->ij",coeff,np.exp(1j*nu[:,None,None]*lag))
    check("jet-recovery",est,expected,5.e-9)


def solve_checks(rng,d):
    v,H,B = harmonics(d)
    M = perturbation(d,B,H)
    maps = forms(d,H,M)
    pts = rng.normal(size=(32,4))
    pts /= np.linalg.norm(pts,axis=1)[:,None]
    for eps,A in maps:
        F = v(pts)@A
        check("feature",F@F.T,kernel(d,pts,pts,eps))
        check("unit",np.sum(F*F,axis=1),1.)
    r = d//2
    eig = d*(d+2)
    t = np.arange(4*d+1)*2*pi/(4*d+1)
    for k in range(5):
        frame = np.linalg.qr(rng.normal(size=(4,4)))[0] if k else np.eye(4)[[0,2,1,3]]
        x = frame[0]
        circles = [circle(x,u,t) for u in frame[1:]]
        mvals = [v(Z) for Z in circles]
        for eps,A in maps:
            J = [jets(d,V@A,r) for V in mvals]
            N = J[0][0][0]
            grad = d*np.stack([j[1][0] for j in J])
            laplace = d*d*sum(j[2][0] for j in J)
            check("eigenfield",laplace/eig,-N)
            check("stress",grad@grad.T/eig,np.eye(3)/3)
            check("tangent",grad@N,0.)
            # Each spatial gradient on a radius-b slice gets a factor 1/b.
            # Use a nonstationary phase and a nonzero fixed expansion rate.
            phi,vel,acc,b,h = .61,.28,-.32,1.17,.13
            s,c = np.sin(phi),np.cos(phi)
            U = np.r_[c,s*N]
            Vp = np.r_[-s,c*N]
            dU = np.zeros((4,len(U)))
            dU[0] = vel*Vp
            dU[1:,1:] = s*grad/b
            signature = np.diag([-1.,1.,1.,1.])
            norm = np.trace(signature@dU@dU.T)
            T = dU@dU.T-.5*norm*signature
            rho,pressure = (vel**2+eig*s**2/b**2)/2,vel**2/2-eig*s**2/(6*b*b)
            check("tensor",T,np.diag([rho,pressure,pressure,pressure]))
            box = -(acc+3*h*vel)*Vp+vel**2*U+np.r_[0.,s*laplace/b**2]
            forcing = (acc+3*h*vel+eig*s*c/b**2)/s
            pole = np.zeros_like(U)
            pole[0] = 1.
            check("forced-wave",(box+norm*U)/eig,forcing*(pole-c*U)/eig)
            arr = np.stack([j[i][0] for i in range(r+1) for j in J])
            gram = arr@arr.T
            if eps == 0.:
                base = gram
            else:
                # All products whose total order is <2r agree, including
                # the lower-order obstruction. At order 2r the first
                # coordinate circle gives an explicit witness.
                check("hidden-jet",(gram-base)[:-3,:],0.)
                if k == 0:
                    witness = (-1)**r*factorial(2*r)/d**(2*r)
                    assert abs(gram[-3,-3]-base[-3,-3]) > 1.e-8
                    check("visible-jet",(gram[-3,-3]-base[-3,-3])/eps,witness)
            reconstruct(d,J[0],kernel(d,circles[0],circles[0],eps))
    # The perturbed kernel really varies at equal x.y. The two sample pairs
    # below have the same inner product, including for odd d.
    x = np.array([[1.,0.,0.,0.]])
    a = pi/(4*r)
    y = np.array([[.5,0.,sqrt(.75),0.],[.5,0.,sqrt(.75)*np.cos(a),sqrt(.75)*np.sin(a)]])
    check("isotropic-base",np.diff(kernel(d,x,y,0.)),0.)
    assert abs(np.diff(kernel(d,x,y,maps[1][0]))[0,0])>1.e-4
    print(f"harmonics: ell={d} dim={(d+1)**2}, lambda={eig}, jet={r}, "
          f"PSD edge={2/(d+1):.8f}, normalized witness={witness:.6g}")


if __name__ == "__main__":
    rng = np.random.default_rng(SEED)
    for d in DEGREES:
        solve_checks(rng,d)
    print("harmonics seed",SEED,"90 Gram reconstructions and wave checks")
    print("max scaled errors", " ".join(f"{k}={v:.2g}" for k,v in sorted(errors.items())))
