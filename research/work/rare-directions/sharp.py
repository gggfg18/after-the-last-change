"""Check V1--V3 against the explicit killed process, including negative modes of I-H."""
import numpy as np
from scipy.linalg import expm, solve, eigh
from scipy.optimize import brentq
def test(seed):
    rng=np.random.default_rng(seed)
    n=8
    # Pairs with strong hidden mixing and weak counted channels ensure I-H has a negative eigenvalue.
    pi=rng.uniform(.9,1.1,n);pi*=.97/pi.sum()
    ff=rng.uniform(.004,.015,(n,n))*np.triu(np.ones((n,n)),1)
    ff[-1,:]=0;ff[:,-1]=0
    hid=rng.uniform(.002,.005,(n,n))
    hid=np.triu(hid,1)
    hid[0,1]=1.
    Z=ff+ff.T+hid+hid.T
    scale=(Z.sum(axis=1)/pi).max()
    L=(hid+hid.T)/(scale*pi[:,None]);L-=np.diag(L.sum(axis=1))
    C=ff/(scale*pi[:,None])
    a=C.sum(axis=1);b=ff.sum(axis=0)/(scale*pi)
    D=a+b
    H=np.diag(D)-L
    A=pi@D
    I=np.eye(n);one=np.ones(n);sq=np.sqrt(pi)
    lam,V=eigh(H*sq[:,None]/sq[None,:])
    assert lam.min()>0 and lam.max()>1
    weight=(V.T@sq)**2
    q=weight*(1-lam)**2
    idle=1-pi.sum()
    assert sum(q)+idle<=1-A+1e-12
    u=[one]
    for m in range(6):
        u.append(solve(H,C@u[-1]))
    for T in [.35,3.,21.,120.]:
        E=expm(-T*H);g=solve(H,one-E@one)
        w=(I-H)@g
        assert np.allclose(w,solve(H,(I-E)@(1-D))) and w.min()>=0
        d=(q@np.exp(-T*lam)+idle)/(1-A)
        M=(pi*D)@w
        Q=(pi*w)@(H@w)
        gap=(1-A)*(1-d)-M
        assert abs(gap-(pi*(1-D))@E@D)<2e-11
        assert 0<=M<=(1-A)*(1-d)+1e-11
        assert Q<=T*(1-A)*(1-d)**2/(-np.log(d))+2e-10
        for j in [1,3,6]:
            Pg=(pi*g)@C@u[j-1]
            Pw=(pi*w)@C@u[j-1]
            assert 0<Pw<=Pg<=Pw+A*2**(-j)+1e-12
            for alpha in [2.1,3.,7.,17.]:
                x=brentq(lambda t:np.expm1(t)-alpha*t,1e-6,25)
                lc=(alpha-1)*np.log1p(-1/alpha)-np.log(alpha)
                lm=alpha*np.log1p(-np.exp(-x))-np.log(x)
                v3=np.log(A/2)+(j-1)*lc+(alpha-2)*np.log(M)+np.log(Q)
                v1=np.log(A*T/2)+(j-1)*lc+lm+(alpha-1)*np.log1p(-A)
                assert alpha*np.log(Pw)<=v3+1e-10 and v3<=v1+1e-10
for seed in range(24):test(seed)
print('V1-V3: 24 signed-spectrum examples with inert component, 1152 parameter checks passed.')
