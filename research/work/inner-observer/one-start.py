"""Rebuild a reversible apparatus from its input effects, including all live branches."""
import numpy as np
from math import pi
from scipy.linalg import null_space,block_diag,expm

def test(m,theta,L):
    dates=np.arange(1,m+1)
    post=L-1-dates
    weights=(1/post)/sum(1/post)
    X=np.array([[0,1],[1,0]])
    P=[np.diag([1,0]),np.diag([0,1])]
    root={():np.eye(2,dtype=complex)}
    layers=[root]
    rtot=2
    for j in dates:
        F=np.sin(j*theta/2)**2
        rtot+=2*j+(L-1-j)*(2 if min(F,1-F)<1e-12 else 4)
    for t in range(1,L):
        s={}
        for j,p in zip(dates,weights):
            for a in range(2):
                z=expm(-1j*theta*min(j,t-1)*X/2)[:,a]*np.sqrt(p)
                if t<=j:
                    s[j,a]=np.linalg.norm(z)*P[a][a:a+1]
                else:
                    for b in range(2):
                        if abs(z[b])>1e-12:
                            s[j,a,b]=z[b]*P[a][a:a+1]
        layers.append(s)
    J=[]
    for old,new in zip(layers,layers[1:]):
        A=np.vstack(list(old.values()))
        B=np.vstack(list(new.values()))
        D=np.zeros((len(B),len(A)),complex)
        for k,x in old.items():
            rows=np.array([l[:len(k)]==k for l in new])
            if not k:D=B
            else:
                i=list(old).index(k)
                D[rows,i]=(B[rows]@x.conj().T).ravel()/np.linalg.norm(x)**2
        assert np.linalg.norm(D@A-B)<1e-11
        assert np.linalg.norm(D.conj().T@D-np.eye(len(A)))<1e-11
        J.append(D)
    sizes=[2]+list(map(len,layers[1:]))
    offsets=np.cumsum([0]+sizes)
    total=sum(sizes)
    assert rtot==total
    basis=[]
    for t in range(L):
        C=np.eye(2) if t==0 else null_space(J[t-1].conj().T)
        for v in C.T:
            path=np.zeros((total,L-t),complex)
            for k in range(t,L):
                path[offsets[k]:offsets[k+1],k-t]=v
                if k<L-1:v=J[k]@v
            basis.append(path)
    Q=np.hstack(basis)
    assert np.linalg.norm(Q.conj().T@Q-np.eye(total))<1e-10
    energies=np.concatenate([np.arange(w.shape[1])*2*pi/w.shape[1] for w in basis])
    Z=np.hstack([np.fft.ifft(w,axis=1,norm='ortho') for w in basis])
    V=(Z*np.exp(-1j*energies))@Z.conj().T
    assert np.isclose(energies.max(),2*pi*(1-1/L))
    assert np.linalg.norm((Z[:2]*energies)@Z[:2].conj().T-np.eye(2)*pi*(1-1/L))<1e-10
    init=np.eye(total,2,dtype=complex)
    Y=init
    for t in range(L):
        M=np.vstack(list(layers[t].values()))
        assert np.linalg.norm(Y[offsets[t]:offsets[t+1]]-M)<1e-10
        for k in range(1,t):
            for i,l in enumerate(layers[k]):
                v=np.linalg.matrix_power(V,t-k)[:,offsets[k]+i]
                st=np.array([l==h[:len(l)] for h in layers[t]])
                assert abs(np.linalg.norm(v[offsets[t]:offsets[t+1]][st])-1)<1e-10
        Y=V@Y
    assert np.linalg.norm(Y-init)<1e-10
    assert np.ptp(weights*post/L)<1e-13
    return total,weights@post/L

if __name__=="__main__":
    for j,th,n,d in [(1,.732,3,8),(3,.732,5,38),(3,pi/2,5,34),(3,pi,5,26),(4,pi/3,9,None)]:
        D,eta=test(j,th,n)
        if d:assert D==d
        print('m=%d; L=%d; dimension=%d; accepted fraction=%.8f'%(j,n,D,eta))
    eta=10/(12*sum(1/x for x in range(1,11)))
    print('m=10 unbiased completed dates; eta=%.8f'%eta)
    assert round(eta*100,2)==28.45
