from math import log,exp,expm1
import numpy as np
def machine(n,K,z=2.):
    p=z/(1+z);q=1/(1+z);L=log(z);g=2*(K-1)/(n-1)
    e=1/(1+z**K);s=1-e
    x=np.linspace(1-K,K-1,n)
    alpha=np.zeros(n);alpha[n//2]+=.5;alpha[(n-1)//2]+=.5
    right=np.zeros(n);left=np.zeros(n)
    right[-1]=s;left[0]=e
    for i in range(n-1):
        initial=alpha[i+1:].sum()
        u=s-initial;v=e-initial
        right[i]=(u-z**(x[i+1]-1)*v)/(-expm1((g-2)*L))
        left[i+1]=right[i]-u
    A=np.maximum(right/p,left/q)
    return x,alpha,A,right/p/A,left/q/A

from fractions import Fraction as Q
def exactsolve(M,c):
    n=len(c);A=[[Q(t) for t in list(M[i])+[c[i]]] for i in range(n)]
    for i in range(n):
        row=A[i];pivot=row[i]
        A[i]=[t/pivot for t in row]
        for j in range(n):
            if i!=j:
                K=A[j][i]; A[j]=[v-K*w for v,w in zip(A[j],A[i])]
    return np.array([v[-1] for v in A],dtype=object)
from scipy.optimize import linprog
def absorb(alpha, r,l,p):
    n=len(alpha)
    x=r*p;y=l*(1-p)
    chain=np.diag(1-x-y)+np.diag(x[:-1],1)+np.diag(y[1:],-1)
    T=np.linalg.solve(np.eye(n)-chain.T,alpha)
    assert np.all(T>0)
    return T[-1]*x[-1],T
def verify():
    for n in range(2,24):
        for k in (1.04,(n+1)/2,n-.1):
            for z in (1.06,1.32,2.):
                x,alpha,T,r,l=machine(n,k,z);p=z/(1+z)
                assert 0<min(r.min(),l.min()) and max(r.max(),l.max())<=1+1e-13
                u,A=absorb(alpha,r,l,p);v,B=absorb(alpha,r,l,1-p)
                assert np.allclose(A,T,rtol=1e-6)
                assert np.allclose(A/B,z**x,rtol=1e-6)
                assert abs(v-1/(1+z**k))<1e-8 and abs(v+u-1)<1e-8
                assert abs(A.sum()/B.sum()-1)<1e-6
    print('E1: 198 finite chains, both worlds and all visit counts verified')
def reconstruct():
    # Reconstruct random kernels on prescribed orbit counts using the two-component constraints in D2.
    n=4; z=2; k=log(9)/log(z);p=2/3;q=1-p
    x,alpha,A,r,l=machine(n,k,z);B=A/z**x
    sources=np.vstack([np.column_stack((p*A,q*B)),np.column_stack((q*A,p*B))])
    dest=np.vstack([np.column_stack((A-alpha,B-alpha)),[.9,.1],[.1,.9]])
    def check(U,V):
        xx=np.vstack([U,V]);grid=np.unique(np.r_[0,xx[:,0]/xx[:,1]])
        return min(abs(np.maximum(U[:,0]-t*U[:,1],0).sum()-np.maximum(V[:,0]-t*V[:,1],0).sum()) if t==0 else np.maximum(U[:,0]-t*U[:,1],0).sum()-np.maximum(V[:,0]-t*V[:,1],0).sum() for t in grid)
    assert check(sources,dest)>-1e-11
    d=dest.copy();d[-2:]=[[.91,.09],[.09,.91]]
    assert check(sources,d)<-1e-5
    lsrc=len(sources); ldest=len(dest)
    left=np.kron(np.eye(lsrc),np.ones((1,ldest)))
    wd=np.kron(sources.T,np.eye(ldest))
    result=linprog(np.zeros(lsrc*ldest),A_eq=np.vstack([left,wd]),b_eq=np.r_[np.ones(lsrc),dest.T.flatten()],method='highs')
    assert result.success
    kernel=result.x.reshape(lsrc,ldest)
    for prob,true in ((p,.9),(q,.1)):
        M=prob*kernel[:n]+(1-prob)*kernel[n:]
        T=np.linalg.solve(np.eye(n)-M[:,:n].T,alpha)
        assert abs(T@M[:,n]-true)<1e-8
    print("D3: reassembled the four-state machine by allocation; 90% feasible, 91% excluded for these visit counts")
def exact(n):
    # Exact prediction for the special paired state initialization or the running-difference thresholds.
    k=3;p=Q(2,3)
    bits=range(-k,k+1) if n==7 else range(-k,k)
    T=np.zeros((n,n),dtype=object);ans=np.zeros(n,dtype=object);alpha=np.zeros((1,n),dtype=object)
    if n==7:alpha[0,3]=1
    else:alpha[0,2]=alpha[0,3]=Q(1,2)
    for i,u in enumerate(bits):
        for m,b in [(u+1,p),(u-1,1-p)]:
            stop=int(m not in bits)
            if n==7 and abs(m)==3:stop=Q(7,10)
            if m>0:ans[i]+=b*stop
            if m in bits:T[i,bits.index(m)]+=b*(1-stop)
    visits=exactsolve(np.eye(n,dtype=object)-T.T,alpha[0])
    return visits@ans,sum(visits)
def large(n,k):
    # Work only on the positive side; mirror it to avoid subtraction of small probabilities.
    z=2.;p=2/3;q=1/3;a=log(2);g=2*(k-1)/(n-1);d=2*(n-k)/(n-1)
    b=np.arange(n//2,n,dtype=float)-(n-1)/2
    w=b*g; e=exp(-a*k)/(1+exp(-a*k));s=1-e
    R=(s-s*np.exp(a*(w+g-1-k)))/(-expm1(-a*d));R[-1]=s
    L=(s-s*np.exp(a*(w-g+1-k)))/expm1(a*d)
    if n%2==0:L[0]=(.5-e)/(1-exp(-a*d/2))-(.5-e)
    else:L[0]=R[0]/z
    A=np.maximum(R/p,L/q);cost=np.sum(A*(1+np.exp(-a*w)))
    if n%2:cost-=A[0]
    return cost
if __name__=='__main__':
    verify();reconstruct()
    for n in (4,5):
        x,alpha,T,r,l=machine(n,log(9)/log(2))
        print('E1',n,'mean steps',T.sum(),'right',r,'left',l)
    assert exact(7)==(Q(9,10),Q(621,80))
    assert exact(6)[0]==Q(116,127)
    print('F2 and F3: six-state exception',exact(6),'seven-state optimum',exact(7))
    for n in (4,5,6,7):
        for k in (1.6,n-.22):
            assert abs(large(n,k)-machine(n,k)[2].sum())<1.e-8
    for gamma in (.75,.86,.98):
        ratio=large(100000,gamma*100000)/100000 *2/3*(2**(2-2*gamma)-1)
        assert abs(ratio-1)<.002
        print('E4',gamma, 'large design/prediction',ratio)
    for h in (0.1,1,5):
        n=100000;ratio=large(n,n-h)/n**2*4/3*log(2)*h
        assert abs(ratio-1)<.001
        print('E3',h,'large design/prediction',ratio)
