"""Finite checks of entropy integrals, cost weights, flags and scheduling, KP35-52.
Only the analytic proof covers arbitrary dates and unbounded spectra."""
from math import log, sqrt, pi
import numpy as np
from scipy.integrate import quad
from scipy.special import rel_entr
rng=np.random.default_rng(676)
def near(a,b,tol=2.e-10):np.testing.assert_allclose(a,b,atol=tol,rtol=tol)
def div(p,q):return rel_entr(p,q).sum()
def bias(w):
    q=np.array([1.])
    for b in w:q=np.kron(q,[(1+b)/2,(1-b)/2])
    return np.ones_like(q)/len(q),q
def total(p,q):return np.abs(p-q).sum()/2
def costs(p,q):
    # A sparse transport. Nonnegative remainder goes through unchanged.
    ratio=q/p
    src=np.where(p>q)[0]; dst=np.where(q>p)[0]
    a=p-q; b=-a
    incoming=p.copy()
    target=np.zeros_like(p)
    edges=[]
    price=0.; weight=0.
    i=j=0
    while i<len(src) and j<len(dst):
        ii=src[i];jj=dst[j]
        d=min(a[ii],b[jj])
        if d>1.e-22:
            u=d*min(2,1/(1-ratio[ii]))
            v=d*min(2,1/(ratio[jj]-1))
            m=max(1/ratio[ii],ratio[jj],1.)
            eta=2.**(-max(8,int(np.ceil(np.log2(2*m)))))
            assert u>=d/(1-eta)-1.e-17 and v>=eta*d
            assert u>d and v>0 and u+v<=4*d*(1+1.e-12)
            # Coordinate probabilities when the switch lies in its original line
            # and when it has left it. The same rule is applied to both labels.
            incoming[ii]-=u;incoming[jj]-=v
            target[ii]+=u-d;target[jj]+=v+d
            cost=log(m)+1.
            price+=(u+v)*cost
            weight+=d*(1+log(ratio[jj])-log(ratio[ii]))
            edges.append((ii,jj,u,v,d))
        a[ii]-=d;b[jj]-=d
        if a[ii]<=0:i+=1
        if b[jj]<=0:j+=1
    assert np.min(incoming)>-1.e-12
    near(incoming+target,q)
    near(weight,total(p,q)+div(p,q)+div(q,p))
    assert price<=4*weight+1.e-11
    return incoming,edges
def flags():
    p,q=bias([.15,.45])
    blank,edges=costs(p,q)
    n=len(p);aux=n+4*len(edges)
    v=np.zeros((n,aux));z=np.zeros((n,n,aux));i=0
    for i in range(n):
        v[i,i]=sqrt(max(blank[i],0)/p[i]);z[i,i,i]=v[i,i]
    for k,(i,j,u,w,d) in enumerate(edges):
        for rev,(x,y,m,t) in enumerate([(i,j,u,(w+d)/(u+w)),(j,i,w,(u-d)/(u+w))]):
            # for a given source reuse one stay slot, all jump slots orthogonal
            h=n+2*k+rev
            v[x,h]=sqrt(m/p[x])
            z[x,x,h]=v[x,h]*sqrt(1-t)
            z[x,y,h+2*len(edges)]=v[x,h]*sqrt(t)
    e=np.eye(aux)[0]
    for i in range(n):
        d=v[i]-e
        W=np.eye(aux)-2*np.outer(d,d)/(d@d) if d@d>1.e-18 else np.eye(aux)
        near(W@v[i],e)
        z[:,i,:]=z[:,i,:]@W.T
    near(np.einsum('iaj,kaj->ik',z,z),np.eye(n))
    near(np.einsum('i,iaj,ibj->ab',p,z,z),np.diag(q))
    print("Source-conditioned orthogonal slots mapped to common blank, four labels, final density OK")
def finite():
    for n in range(1,10):
        for b in (np.full(n,.0001),np.full(n,.74),rng.uniform(.01,.93,n),rng.uniform(0,.2,n)):
            p,q=bias(b)
            near(div(p,q),-.5*np.log1p(-b*b).sum())
            assert div(q,p)<=div(p,q)+1e-12
            B=2*div(p,q)
            assert .02*min(1,sqrt(B))<=total(p,q)<=min(1,.5*sqrt(B))+1.e-10
            costs(p,q)
    print("36 product targets through 512 labels, exact transport, relative entropy checks OK")
def integral():
    # Positive Hamiltonian with energies 0 and 1.
    # Outcome 0 starts with probability 1. p0(t)=1-4b(1-b) sin^2(t/2).
    # Fold the whole real axis onto [-pi,pi] via sum(t+2pi n)^-2.
    for b in [.01,.17,.39,.61,.91]:
        c=4*b*(1-b)
        J=quad(lambda t:-np.log1p(-c*np.sin(t/2)**2)/(2*np.sin(t/2)**2),0,pi)[0]
        near(J,2*pi*min(b,1-b))
        assert J<=2*pi*b+1.e-10
    # Non-point input with probability imbalance, diagonal initial state.
    for p0 in [.01,.45,.98]:
        p=np.array([p0,1-p0])
        for b in [.2,.7]:
            def integrand(t,fn):
                g=4*b*(1-b)*np.sin(t/2)**2
                return fn(p,(1-g)*p+g*p[::-1])/(2*np.sin(t/2)**2)
            E=p@np.array([b,1-b])
            assert quad(integrand,0,pi,args=(div,))[0]<2*pi*E
            assert quad(integrand,0,pi,args=(total,))[0]<2*pi*E
    print("Entropy inequality over the full real line, including equality and mixed input.")
def pairsignals():
    # KP46-48, distinct from the channel-version Choi tests.
    # Independent deconvolution with k(x) and a finite Fourier grid.
    from protect_test import kernel,overlap
    from scipy.signal import fftconvolve
    from scipy.integrate import cumulative_trapezoid
    from scipy.special import betainc
    step=1./2048
    grid=np.arange(-6,6,step)
    tpos=np.arange(0,12,step)
    edge=np.abs(grid-.5)
    freq=2*np.pi*np.fft.rfftfreq(len(grid),step)
    use=freq<3600
    wave=overlap(freq[use])
    k=kernel((np.arange(2*len(grid)-1)-len(grid)+1)*step,1.)
    for m in [10,16]:
        eta=2.**-m
        a=np.sinc(16*tpos/pi)**(2*m)
        tails=-cumulative_trapezoid(a[::-1],tpos[::-1],initial=0.)[::-1]
        tails/=2*tails[0]
        g=np.sinc(16*grid/pi)**(2*m)
        extra=np.divide(g,1-g,out=np.zeros_like(g),where=grid>.75)
        w=tails[np.rint(edge/step).astype(int)]
        l=1-betainc(14,14,np.clip(8*grid-1,0,1))
        h=betainc(14,14,np.clip(8*grid-6,0,1))
        f=(-l*w+h*(w+extra))/eta
        ft=np.fft.rfft(f);ft[use]/=wave;ft[~use]=0
        x=np.fft.irfft(ft,len(grid))
        assert np.max(np.abs(x))<eta
        res=fftconvolve(k,x,mode="valid")*step
        # use q_* or its complementary tail to avoid loss of precision
        gap=np.where(grid<=0,(1-g)*(w+eta*res),
                  np.where(grid>=1,(1-g)*(eta*res-w)-g,0.))
        assert abs(gap).max()<1.e-9
        for ri,rj in [(2*eta,.5/eta),(.5,2.),(.87,1.04)]:
            uu=min(2,1/(1-ri));vv=min(2,1/(rj-1))
            assert min(uu-1/(1-eta),uu-x.max(),vv+x.min())>0
        print('Paired transfer m=%d, max sampled residual <1e-9 and positive margins'%m)
def deadlines():
    for _ in range(100):
        t=np.sort(np.exp(rng.uniform(-4,7,80)))
        b=-np.log1p(-rng.uniform(0,.99,len(t))**2)
        B=np.cumsum(b);dt=-np.diff(np.r_[1/t,0])
        near(B@dt,np.sum(b/t))
        exact=(B+np.sqrt(B))@dt
        cost=0
        for j in range(20):
            u=t[0]*2**j
            z=b[(t>=u)&(t<2*u)].sum()
            cost+=(z+sqrt(z))/u
        assert exact<=cost+1e-10 and cost<=4*exact+1e-10
    for n in [10,100,10000]:
        x=np.arange(1,n+1,dtype=float)
        print("N=%d reciprocal schedules: linear %.8f, square %.8f"%(n,np.sum(1/x),np.sum(1/(x*x))))
if __name__=='__main__':
    flags();finite();integral();deadlines();pairsignals()
