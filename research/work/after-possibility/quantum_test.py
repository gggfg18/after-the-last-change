"""Finite checks for NP21-32. No extrapolation from finite sizes is used.

Each box is the first H levels above a filled past, with a finite subtree
in each level. All other exterior sites are empty. Units J=1, q=3, lambda=1.
"""
from math import fsum, sqrt
import numpy as np
from scipy.linalg import eigh, svdvals

J, q = 1., 3
lam = (q-2)*J
tol = 3e-10


def comb(m):
    # First m vertices along a branch, next m are one side twig each.
    return [(i-1,i) for i in range(1,m)] + [(i,i+m) for i in range(m)]


class Box:
    def __init__(self, edges, H):
        n = 1+max(max(e) for e in edges)
        assert len(edges)==n-1 and H>=1
        self.n, self.H, self.d = n,H,n*H
        self.states = np.arange(1<<self.d)
        self.x = ((self.states[:,None] >> np.arange(self.d)) & 1).astype(np.int16)
        self.flip = self.states[:,None] ^ (1<<np.arange(self.d))
        self.N = self.x.sum(axis=1)
        lattice = self.x.reshape(-1,H,n)
        k = self.N.copy()
        mismatch = 0*self.N
        deg = np.zeros(n,dtype=int)
        for i,j in edges:
            deg[i]+=1
            deg[j]+=1
            k -= (lattice[:,:,i]*lattice[:,:,j]).sum(axis=1)
            mismatch += abs(lattice[:,:,i]-lattice[:,:,j]).sum(axis=1)
        assert max(deg)<=q
        mismatch += (lattice*(q-deg)).sum(axis=(1,2))
        # Count vertical 0 -> 1 and all vertical cut edges directly.
        up = np.diff(lattice,axis=1)
        u = (up>0).sum(axis=(1,2))
        mismatch += abs(up).sum(axis=(1,2))
        mismatch += (lattice[:,-1]-lattice[:,0]).sum(axis=1)
        self.K = k+u
        self.cut = mismatch
        assert np.array_equal(self.cut-(q-2)*self.N,2*self.K)
        assert self.K[0]==0 and min(self.K[1:])>0
        delta = self.K[self.flip]-self.K[:,None]
        self.flat = (delta==0)
        # At each high vertex count the occupied and vacant incoming edges.
        high = (delta<0)
        assert np.all((high*self.x).sum(axis=1)<=self.K)
        assert np.all((high*(1-self.x)).sum(axis=1)<=self.K)
        assert np.all(high.sum(axis=1)<=2*self.K)
        self.low = (delta>0)
        # Also check the local count from neighbors, including the filled past.
        num = np.zeros_like(lattice)
        for i,j in edges:
            num[:,:,j]+=lattice[:,:,i]
            num[:,:,i]+=lattice[:,:,j]
        num[:,0] += 1
        num[:,1:] += lattice[:,:-1]
        num[:,:-1] += lattice[:,1:]
        assert np.array_equal(delta,(1-2*self.x)*(2-num.reshape(self.x.shape)))

    def B(self,w):
        return max((self.flat[1:]@w)/self.K[1:])

    def matrix(self,w,s,h):
        E = J*self.cut-h*self.N
        M = np.diag(E)
        M[self.states[:,None],self.flip] = -s*w
        assert np.max(abs(E[self.flip]-E[:,None])) <= (q+2)*J+h+tol
        return M

    def check_amplitude(self,w,s,f):
        # Sum each unordered edge just once. Count flat edges in both directions.
        f = abs(f)/np.linalg.norm(f)
        prod = f[:,None]*f[self.flip]*w
        flat = s*np.sum(prod*self.flat)
        steep = 2*s*np.sum(prod*self.low)
        kbar = np.dot(f*f,self.K)
        assert flat<=s*self.B(w)*kbar+tol
        assert steep<=2*s*np.linalg.norm(w)*sqrt(2*kbar)+tol
        assert abs(flat+steep-s*np.sum(prod))<tol
        assert flat+steep<=2*s*np.linalg.norm(w)*sqrt(np.dot(f*f,self.N))+tol


def geometry():
    # Exhaustive high-end counts and amplitude inequalities on layered domains.
    count=0
    for edges,H in [([(0,1),(0,2),(0,3)],3),(comb(3),2),(comb(7),1)]:
        b = Box(edges,H)
        count += len(b.N)
        w = .25+1/(np.arange(b.d)+1)
        for f in [np.cos(.35*b.states)+1j*np.sin(.7*b.states),
                  np.exp(-.37*b.N+.05*b.K),1.*(b.K==1)]:
            b.check_amplitude(w,.47,f)
    print("Layered trees: %d configurations, high-end counts and amplitude bounds." % count)
    # The same harmonic weights yield different flat-edge sums after swapping.
    for m in range(2,8):
        b = Box(comb(m),1)
        w1 = np.r_[1/np.arange(1,m+1),2.**(-np.arange(1,m+1))]
        w2 = np.r_[w1[m:],w1[:m]]
        assert np.array_equal(np.sort(w1),np.sort(w2))
        assert b.B(w1)<=6+tol
        trunk = (1<<m)-1
        assert b.K[trunk]==1 and b.flat[trunk,m:].all()
        assert b.B(w2)>=fsum(1/j for j in range(1,m+1))-tol
        # Side sites form a cube of equal-cost configurations.
        cube = trunk+(np.arange(1<<m)<<m)
        assert np.all(b.K[cube]==1)
        F = np.zeros(len(b.N))
        F[cube] = 2.**(-.5*m)
        val = 2*J*(F**2@b.K)-np.sum(F[:,None]*F[b.flip]*w2)
        assert abs(val-(2*J-sum(w2[m:])))<tol
    assert val<0
    trunk_val = 2*J*(F**2@b.K)-np.sum(F[:,None]*F[b.flip]*w1)
    assert trunk_val>0 and abs(trunk_val-(2*J-sum(w1[m:])))<tol
    print("Same weights, seven branches: critical trial %.8f vs %.8f at s=1." % (trunk_val,val))


def local_checks(b,w,s,h,M,f,e0):
    # NP21: all nonempty subsets of sites, every assigned pattern on each.
    D0 = (q+2)*J+h
    for mask in range(1,1<<b.d):
        V = np.flatnonzero((mask>>np.arange(b.d))&1)
        bound = s*np.linalg.norm(w[V])
        # Projecting a real eigenvector and applying (H-E) is equivalent
        # to using the local commutator in the ground-state inequality.
        labels = b.states&mask
        for label in np.unique(labels):
            v = np.where(labels==label,f,0.)
            p = v@v
            residual = v@(M@v-e0*v)
            assert -tol<=residual<=bound*sqrt(p)+tol
            # Product rotation, with a uniform energy decrease for all exteriors.
            t = s*w[V]
            L = np.sum(2*t*t/(np.hypot(D0,2*t)+D0))
            assert L*sqrt(p)<=bound+tol
            u = v.copy()
            for i,theta in zip(V,.5*np.arctan2(2*t,D0)):
                u = np.cos(theta)*u+np.sin(theta)*u[b.flip[:,i]]
            after = u@(M@u)
            assert abs(u@u-p)<tol
            assert e0*p-tol<=after<=v@(M@v)-L*p+tol
    # NP29: joint amplitudes are positive and each bit has a conditional floor.
    assert f.min()>0
    c = .5*(1-D0/np.hypot(D0,2*s*w))
    pp = f*f
    assert np.all(pp[:,None]/(pp[:,None]+pp[b.flip])>=c-tol)
    # Every partial cylinder has probability >= the corresponding product.
    for mask in range(1,1<<b.d):
        bits = ((mask>>np.arange(b.d))&1).astype(bool)
        _,inverse = np.unique(b.states&mask,return_inverse=True)
        assert np.min(np.bincount(inverse,weights=pp)) >= np.prod(c[bits])-tol


def spectrum():
    b = Box([(0,1),(1,2)],2)
    w = np.array([1.,.79,.85,.6,.94,.72])
    W = np.linalg.norm(w)
    B = b.B(w)
    # NP31: transition block norm checked independently via singular values.
    X = np.diag(J*b.cut-lam*b.N)-b.matrix(w,1.,lam)
    for n in range(b.d):
        block = X[np.ix_(b.N==n+1,b.N==n)]
        assert max(svdvals(block))<=sqrt(n+1)*W+tol
    for s,h in [(0.055,lam),(.055,.40),(.055,2.),(.82,lam)]:
        M = b.matrix(w,s,h)
        ev,V = eigh(M)
        f = V[:,0]*np.sign(V[0,0])
        E = ev[0]
        assert E<0 and ev[1]-E>1e-7 and np.linalg.norm(M@f-E*f)<tol
        assert f[0]**2>0
        N = (f*f)@b.N
        kbar = (f*f)@b.K
        b.check_amplitude(w,s,f)
        if s==.82:
            local_checks(b,w,s,h,M,f,E)
        if h==lam and s*(B+2*sqrt(2)*W)<2*J:
            bound = 8*s*s*W*W/(2*J-s*B)**2
            assert 1-f[0]**2<=kbar+tol and kbar<=bound+tol and bound<1
        if h<lam:
            assert 1-f[0]**2<=N+tol and N<=4*s*s*W*W/(lam-h)**2+tol
        if h>lam:
            assert np.min(np.diag(M))<0 and E<np.min(np.diag(M))
        # NP32 finite analogue: the bottom spectral projector and local tests.
        rho = np.outer(f,f)
        P0 = V[:,ev<E+1e-9]@V[:,ev<E+1e-9].T
        assert abs(P0[0,0]-f[0]**2)<tol and np.linalg.norm(P0-rho)<tol
        assert np.linalg.norm(M@rho-E*rho)<tol
        for phi in [V[:,0],V[:,1],V[:,-1]]:
            inequality = (phi@M@phi)*rho-M@rho
            assert min(np.linalg.eigvalsh(inequality))>=-tol
        # A state containing a positive first-excited weight fails this test.
        bad = .5*(rho + np.outer(V[:,1],V[:,1]))
        assert V[:,1]@(E*bad-M@bad)@V[:,1]<-1e-8
        print("Six sites s=%.3f h=%.2f: P(empty)=%.7g, <K>=%.7f." %
              (s,h,f[0]**2,kbar))
    print("Local patterns, one-bit floors, block norms and bottom projectors verified.")


def disjoint_layers():
    # Solvable geometry. At level h only the side sites indexed by I_h
    # carry nonzero transverse field c/2**h. The sets I_h are disjoint.
    def g(r,t):
        return (t*t)/(np.hypot(r*J,t)+r*J)
    for c in (.25,1.,2.):
        product = 1.
        for h in range(1,33):
            m = 1<<h
            t = c/m
            r0 = 1 if h==1 else 2
            reserve = m*g(r0,t)
            cost_above = 2*m*(g(1,t/2)-g(2,t/2))
            assert reserve >= cost_above >= 0
            loss = g(r0,t)/(2*np.hypot(r0*J,t))
            product *= np.exp(m*np.log1p(-loss))
        assert product>0
    # Whole first two activity groups, six trunk sites, six twigs, two
    # levels. Enumerate the 2**18 classical blocks in batches. Per block
    # compute the ground energy of six uncoupled two-by-two matrices.
    active = np.array([6,7,20,21,22,23])
    static = np.setdiff1d(np.arange(24),active)
    u = np.array([.5,.5,.25,.25,.25,.25])
    best = np.full(3,np.inf)
    for j in range(0,1<<18,1<<13):
        x = np.zeros((1<<13,24),dtype=np.int16)
        x[:,static] = (np.arange(j,j+(1<<13))[:,None]>>np.arange(18))&1
        z = x.reshape(-1,2,12)
        k = x.sum(axis=1)
        for v,w in comb(6):
            k -= (z[:,:,v]*z[:,:,w]).sum(axis=1)
        K = k+((1-z[:,0])*z[:,1]).sum(axis=1)
        # Unoccupied active site: horizontal trunk neighbor, opposite level,
        # and a fixed lower neighbor for h=1. There are no active-active links.
        r = 2-x[:,active-6]-x[:,(active+12)%24]-(active<12)
        for i,c in enumerate((.75,2.,4.)):
            energy = 2*J*K + (J*r-np.hypot(J*r,c*u)).sum(axis=1)
            baseline = -2*g(1,c/2)-4*g(2,c/4)
            best[i] = min(best[i],np.min(energy)-baseline)
    assert np.max(abs(best[:2])) < tol
    assert best[2]<-.5
    # For c=4 the dressed empty block loses already in this box. Also
    # compare against the explicit multi-layer trial in a larger domain.
    c = 4.
    trial = 32*(2*J-c)
    ref = -sum((1<<h)*g(1 if h==1 else 2,c/(1<<h)) for h in range(1,33))
    assert trial<ref
    print("Disjoint layers: 262144 static blocks at two levels, exact empty-sector"
          " minimum checked through c=2; higher-field trial wins at 32 levels.")


if __name__=="__main__":
    geometry()
    spectrum()
    disjoint_layers()
