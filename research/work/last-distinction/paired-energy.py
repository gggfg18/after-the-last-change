"""Check the dual and primal tests with random complex local detectors and independent QP."""
import numpy as np
from scipy.optimize import minimize, minimize_scalar
rng=np.random.default_rng(512431)
def pool(e,u,z):
    w=1/(e+u)
    blocks=[]
    for k,t in enumerate(z):
        blocks.append((k,k+1,t,w[k]))
        while len(blocks)>=2:
            i,j,a,b=blocks[-2]
            _,k1,c,d=blocks[-1]
            if a*d>=c*b:break
            blocks[-2:]=[(i,k1,a+c,b+d)]
    s=np.zeros_like(w)
    for i,j,a,b in blocks:
        if b>0:s[i:j]=(a/b)*w[i:j]
    assert np.all(s.cumsum()+1e-9>=z.cumsum())
    return s
def dual(M,p,e,u):
    k=int(M*p)
    theta=M*p-k
    if k==0:return p*u
    r=(1/(e[:k]+u)).sum()
    if theta==0:return k*k/(M*r)
    if k/r>=np.sqrt(theta)*(u+e[k]):
        return (k*k/r+theta*(e[k]+u))/M
    return (k+np.sqrt(theta))**2/(M*(r+1/(u+e[k])))
def compute(M,p,e):
    obj=lambda logu:np.exp(logu)-dual(M,p,e,np.exp(logu))
    return -minimize_scalar(obj,bounds=(-22,12),method='bounded').fun
def random(n,m):
    return rng.normal(size=(n,m))+1j*rng.normal(size=(n,m))
def iso(n,m):return np.linalg.qr(random(n,m))[0]
for trial in range(180):
    M=5
    a=np.sort(rng.random(3));b=np.sort(rng.random(4))
    a-=a[0];b-=b[0]
    e=np.array([*list(a+b[:3]),np.inf,np.inf])
    psi=random(12,2);psi/=np.linalg.norm(psi)
    E=np.sum((a[:,None]+b[None,:])*np.linalg.norm(psi.reshape(3,4,2),axis=2)**2)
    rows=(np.kron(iso(2*M,3),iso(2*M,4))@psi).reshape(M,2,M,2,2)
    z=np.sort([np.linalg.norm(rows[i,:,i]) for i in range(M)])[::-1]
    pi=np.sort(rng.dirichlet(np.ones(M)))[::-1]
    u=np.exp(rng.uniform(-4,5))
    for _ in range(3):
        w=np.sort(rng.random(M))[::-1]
        assert (w@z)**2<=(u+E)*np.sum(w*w/(u+e))+1e-12
    zz=np.minimum(z,np.sqrt(pi))
    y=np.sqrt(np.maximum(0,np.minimum(pi,zz@zz-np.r_[0,pi.cumsum()[:-1]])))
    s=pool(e,u,zz); t=pool(e,u,y)
    assert np.dot(t[:3]**2,e[:3]+u)<=np.dot(s[:3]**2,e[:3]+u)+1e-10<=E+u+1e-8
print('A3-6 complex mixed states and arbitrary local POVMs: 180 trials, 540 tests')
for M in [3,6,10]:
    for _ in range(12):
        p=rng.uniform(1/M,.99)
        e=np.r_[0,np.sort(rng.uniform(.1,6,size=M-1))]
        z=np.sqrt(np.clip(M*p-np.arange(M),0,1)/M)
        u=10**rng.uniform(-5,4)
        s=pool(e,u,z)
        assert abs(s**2@(e+u)-dual(M,p,e,u))<1e-9
        C=compute(M,p,e)
        # Independent constrained primal with no pooling rule given
        res=minimize(lambda s:s**2@e,z,method='SLSQP',jac=lambda s:2*s*e,
                     constraints=[dict(type='ineq',fun=lambda s:1-s@s),
                                  dict(type='ineq',fun=lambda s:np.cumsum(s-z))],
                     options={'ftol':1e-11,'maxiter':500},bounds=[(0,1)]*M)
        assert abs(res.fun-C)<2.e-7 and min(np.cumsum(res.x-z))>-1e-7 and res.x@res.x<1+1.e-7
print('A1,A2: 36 noninteger budget cross-checks, primal vs dual')
for M in range(2,38):
    for d in range(1,M+1):
        t=np.sqrt(M*d)
        C=(int(t)+(t-int(t))**2)/M
        assert 0<=C<=np.sqrt(d/M)+1e-12
        y=np.sqrt(np.clip(M*C-np.arange(M),0,1)/M)
        assert abs(y.sum()-np.sqrt(d))<1e-6
print('A7 dimension bounds including partial last label passed')
for M in [16,128,1024]:
    for p in [.5,.75,.9]:
        e=2.*np.arange(M)
        x=np.clip(M*p-np.arange(M),0,1)/M
        C=compute(M,p,e)
        assert C<=e@x+1e-9
        print('A8,A12  M=%d p=%.2f  local %.8f  matched %.8f'%(M,p,C,e@x))
