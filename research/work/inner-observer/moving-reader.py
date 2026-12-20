"""Simulate a closed, time-independent reader with an unknown qubit drift.
The target is one half of a Bell pair. Both answer qubits are retained.
The two eigenbases of their X operators split the autonomous Hamiltonian.
"""
from math import pi
from itertools import product
import numpy as np

def clock(n):
    D=4*n+2
    y=2*pi*np.arange(D)/D
    k=np.arange(-D//2,D//2)
    F=np.exp(1j*np.outer(y,k))/np.sqrt(D)
    K=(F*k)@F.conj().T
    def packet(phi):
        z=(y-phi+pi)%(2*pi)-pi
        a=(np.sinc(n*z/(2*pi))/np.sinc(z/(2*pi)))**4
        return a/np.linalg.norm(a)
    for phi in [-.012, .317, 1.212]:
        assert np.linalg.norm(F@(np.exp(-1j*phi*k)*(F.conj().T@packet(0)))-packet(phi))<2e-12
    return y,K,packet

had=np.array([[1,1],[1,-1]],complex)/np.sqrt(2)
sigs=list(product((1,-1), repeat=2))
alpha=pi/2
beta=pi
gamma=7*pi/4
def mat(t,om):
    c=np.cos(t*om/2)
    a=-1j*np.sin(t*om/2)
    return np.array([[c,a],[a,c]])
def ideal(phase,t,om):
    vec=[]
    for a,b in sigs:
        v=mat(t-beta+phase,om)@np.diag([1,b])@mat(beta-alpha,om)@np.diag([1,a])@mat(alpha-phase,om)
        vec.extend(v.ravel()/np.sqrt(8))
    assert abs(np.linalg.norm(vec)-1)<1e-13
    return np.array(vec)

def density(n,om,settings):
    y,K,packet=clock(n)
    D=len(y)
    A=np.stack([packet(phi) for phi,_ in settings],axis=1)
    T=np.array([z for _,z in settings])
    res=np.zeros((len(T),16,16),complex)
    errors=[]
    for edge in (beta-pi/D,beta+pi/D):
        full=[]
        for a,b in sigs:
            sign=np.ones(D)
            sign[(y>=alpha)&(y<edge)]=a
            sign[(y>=edge)&(y<gamma)]=a*b
            # Multipliers on the target qubit and the two memory eigenkets
            init=np.zeros((D,len(T),2,2),complex)
            init[:,:,0,0]=A/np.sqrt(8)
            init[:,:,1,1]=(A*sign[:,None])/np.sqrt(8)
            ev=np.einsum('ij,dkjr->dkir',had,init)
            for j,x in enumerate([1,-1]):
                eig,V=np.linalg.eigh(K+np.diag(x*om*sign/2))
                w=(V.conj().T@ev[:,:,j,:].reshape(D,-1)).reshape(D,len(T),2)
                w*=np.exp(-1j*np.outer(eig,T))[:,:,None]
                ev[:,:,j,:]=(V@w.reshape(D,-1)).reshape(D,len(T),2)
            fin=np.einsum('ij,dkjr->dkir',had,ev)
            fin[:,:,1,:]*=sign[:,None,None]
            full.append(fin.reshape(D,len(T),4))
        f=np.concatenate(full,axis=2)
        res+=np.einsum('dki,dkj->kij',f,f.conj())/2
    assert np.max(abs(np.trace(res,axis1=1,axis2=2)-1))<2e-12
    J=np.kron(np.kron(had,had),np.eye(4))
    for r,(delta,time) in zip(res,settings):
        v=ideal(delta,time,om)
        q=np.outer(v,v.conj())
        dist=np.sum(abs(np.linalg.eigvalsh(r-q)))/2
        def flip(A):
            return np.trace((J@A@J.conj().T)[4:12,4:12]).real
        assert abs(flip(q)-np.sin((beta-alpha)*om/2)**2)<2e-14
        assert abs(flip(q)-flip(r))<=dist+1e-12
        errors.append([dist,abs(flip(q)-flip(r))])
    return np.array(errors)

if __name__=='__main__':
    settings=list(product([-pi/32,-.043,0,.019,pi/32],[1.5*pi,1.55*pi,13*pi/8]))
    curves=[]
    for n in (8,16,32,64):
        errors=np.vstack([density(n,om,settings) for om in (0.,.5,1.,2.,2.75)])
        m,q=errors.max(axis=0)
        curves.append(m)
        print('n=%d clock=%d max sample trace distance=%.8f flip deviation=%.8f n^2*dist=%.5f'%(n,4*n+2,m,q,n*n*m))
        assert m<60/n**2
    assert curves[-1]<curves[0]/30
    print('300 finite experiments compared; no bound on unsampled inputs inferred.')
