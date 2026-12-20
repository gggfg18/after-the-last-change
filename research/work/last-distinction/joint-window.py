"""Finite independent checks for B1-B12. No SDP optimum or infinite limit inferred."""
from fractions import Fraction as F
from math import isqrt
from itertools import product
import numpy as np


def proj(t, n, gam):
    """Prediction coefficients by exact rational Gaussian elimination."""
    aug = [[gam(j-i) for j in range(n)] + [gam(t-i)] for i in range(n)]
    for i in range(n):
        a = aug[i][i]
        assert a > 0
        aug[i] = [x/a for x in aug[i]]
        for j in range(n):
            if i != j:
                k = aug[j][i]
                aug[j] = [v-k*w for v,w in zip(aug[j], aug[i])]
    c = [row[-1] for row in aug]
    return 1-sum(gam(t-i)*c[i] for i in range(n)),c


def spectral():
    g = lambda k: F(1) if not k else F(1,2) if abs(k)==1 else F(0)
    p,c = proj(1,1,g)
    assert p==F(3,4) and c==[F(1,2)]
    for m in range(2,12):
        # x=(e_1+(e_0-e_-1)/2)/sqrt(2), then move m places.
        # Orthogonal complement to m adjacent sums has alternating signs.
        beta = [g(m+1-i)-c[0]*g(m-i) for i in range(m)]
        inv = np.linalg.inv(np.array([[float(g(i-j)) for j in range(m)] for i in range(m)]))
        b = np.array(beta,float)
        assert abs(b@inv@b-float(F(m,8*(m+1))))<1e-13
    count = 0
    for r,m in product(range(6),range(1,9)):
        q=r+1
        t=m+r
        T=3*t+q+10
        g=lambda k: {0:F(1),q:F(5,12),T:F(1,16)}.get(abs(k),F(0))
        p,c=proj(t,m,g)
        assert 0<p<=F(119,144)<F(5,6)
        assert g(T)-sum(a*g(T-t+j) for j,a in enumerate(c))==F(1,16)
        for n in range(1,m+1):
            assert proj(n+r,n,g)[0]>=p
            assert proj(n+q,n,g)[0]>=F(5,6)
            assert proj(T,n,g)[0]>=F(5,6)
        count+=1
    print('B2-B5: 10 late projections and',count,'rational two-date witnesses.')


def markov():
    for q in range(1,6):
        c=F(-3,5)
        g=lambda k: c**(abs(k)//q) if k%q==0 else F(0)
        for r,n in product(range(7),range(1,7)):
            k=r//q+1
            bound=1-c**(2*k)
            assert proj(n-1+k*q,n,g)[0]==bound
            assert proj(n+r,n,g)[0]>=bound
    # One non-geometric trigonometric density and a proper divisor example.
    g=lambda k:{0:F(1),1:F(1,2)}.get(abs(k),F(0))
    assert g(2)-g(1)*g(1)==F(-1,4)
    r=F(9,10)
    # f=(1-rz)/(1-r^3 z^3), P=(1+rz+r^2z^2).
    c=r**3
    def corr(k):
        j,k=divmod(abs(k),3)
        return c**j*[F(1),-r/(1+r*r),-c*r/(1+r*r)][k]
    assert max(abs(corr(k)) for k in range(1,60))==c
    assert all(corr(3+j)==c*corr(j) for j in range(40))
    assert proj(2,2,corr)[0]==(1-c*c)/(1+r*r)
    print('B6-B8: 210 geometric predictors and two rigidity checks.')


def controlled(vec, tmax, data_dim, head_min):
    # W acts on both the head and a data alphabet blank/00/11 per cell.
    # Decompose the two exceptional head positions into psi and h.
    d=vec.reshape((-1,)+(3,)*data_dim).copy()
    inv=np.sqrt(.5)
    B=np.array([[0,inv,inv],[inv,.5,-.5],[inv,-.5,.5]])
    def H():
        i=0-head_min
        x,y=d[i].copy(),d[i-1].copy()
        d[i]=inv*(x-y)
        d[i-1]=inv*(x+y)
    def Hinv():
        i=0-head_min
        x,y=d[i].copy(),d[i-1].copy()
        d[i]=inv*(x+y)
        d[i-1]=inv*(y-x)
    H()
    for j in range(tmax+1):
        i=j-head_min
        for k in range(max(j,1)):
            d[i]=np.moveaxis(np.tensordot(B,d[i],axes=([1],[k])),0,k)
    Hinv()
    return d.reshape(vec.shape)


def branch_check(improved=False):
    # Keep four sites, read through step four. All allowed prefixes,
    # including irregular repeats. This finite check includes backtracking.
    T=4
    mn=-2
    dim=3**T
    initial=np.zeros((T-mn+1,dim))
    initial[-mn,0]=initial[-mn-1,0]=np.sqrt(.5)
    W=lambda v:controlled(v,T,T,mn)
    assert np.linalg.norm(W(initial)-initial)<1e-13
    def move(v):
        d=W(v)
        if improved:
            # The decoded first-pair minus component uses T=UR.
            slices=d.reshape((len(v),3,-1))
            i=-mn
            a,b=(slices[[i,i-1],1,:]-slices[[i,i-1],2,:])*np.sqrt(.5)
            difference=np.stack(((a-b)*np.sqrt(.5)-a,(a+b)*np.sqrt(.5)-b))
            slices[[i,i-1],1,:]+=difference*np.sqrt(.5)
            slices[[i,i-1],2,:]-=difference*np.sqrt(.5)
        assert np.linalg.norm(d[-1])<1e-12
        return W(np.roll(d,1,axis=0))
    free=initial
    for k in range(1,T+1):
        free=move(free)
        assert np.linalg.norm(free.reshape(free.shape[0],3**k,-1)[:,:,1:])<1e-13
    def visit(v,k,hist,score,weight):
        if k>T:
            if score:
                assert weight-1e-13<=1 and weight+1e-13>=5/8
                leaves.append(weight)
            return
        vv=move(v)
        for n in range(max(1,k-1)+1):
            for word in product((1,2),repeat=n):
                if hist[:min(n,len(hist))]!=word[:min(n,len(hist))]:
                    continue
                w=hist if len(hist)>=n else word
                cut=(slice(None),)+word
                sh=(len(vv),)+(3,)*T
                y=np.zeros(sh)
                y[cut]=vv.reshape(sh)[cut]
                ratio=np.sum(y*y)*2**len(w)
                visit(y.reshape(vv.shape),k+1,w,score or bool(n),ratio)
    leaves=[]
    visit(initial,1,(),False,1.)
    target=.5+(.5+.5/np.sqrt(2))**2/4 if improved else .625
    assert abs(min(leaves)-target)<1e-13
    print('B14:' if improved else 'B4:', 'direct two-tape gates through step 4,',len(leaves),'successful leaves; minimum ideal fraction %.9f'%min(leaves))


def tangent():
    def root_bounds(z):
        m=10**14
        i=isqrt((z*m*m).__floor__())
        lo,hi=F(i,m),F(i+1,m)
        assert lo*lo<=z<hi*hi
        return lo,hi
    for k,u,goal in [(1,F(81,200),F(66172,100000)),(2,F(12,25),F(69687,100000))]:
        l,h=root_bounds((1-u*u)/2)
        i,j=root_bounds(1-u*u/2)
        a,A=l+u/2,h+u/2
        b,B=1+(i-1)/k,1+(j-1)/k
        c,C=F(1,2)-u/(2*l),F(1,2)-u/(2*h)
        d,D=u/(2*k*j),u/(2*k*i)  # negative derivative of B
        assert min(a,b,c,d)>0
        gap=max(abs(c*b-A*D),abs(C*B-a*d))
        upper=(A*B+gap**2/(4*c*d))**2
        assert upper<goal
        print('B14: tangent proof k=%d, rational upper %.10f'%(k,float(upper)))


def data_plan():
    # Nonuniform, not always valid records. Every fixed table, followed by
    # a simple feedback tree, tests the simultaneous renaming argument.
    words=list(product((0,1),repeat=3))
    records=[((0,), (0,1), (0,1,1)),((1,),(1,1),(1,0,0)),((),(0,1),(0,1,0))]
    weights=[F(3,10),F(1,2),F(1,5)]
    def valid(r,times):
        v=()
        for t in times:
            x=r[t-1]
            if len(x)!=t or x[:len(v)]!=v:
                return False
            v=x
        return True
    def prob(times):
        return sum(w for w,r in zip(weights,records) if valid(r,times))
    for mask in range(1,8):
        times=[t for t in range(1,4) if mask&(1<<(t-1))]
        n=max(times)
        q=prob(times)
        for word in product((0,1),repeat=n):
            m=F(0)
            for flip in words:
                for w,r in zip(weights,records):
                    if valid(r,times) and tuple(a^b for a,b in zip(r[n-1],flip))==word:
                        m+=w/8
            assert m==q/2**n
    assert (prob([1,2])+prob([1,3]))/2>=min(prob([1,2]),prob([1,3]))
    # A finite feasible matrix for the recursion. A correlated head with
    # three different firing times, each on a different deterministic orbit.
    T=3
    state={0:np.sqrt(.2),10:np.sqrt(.3),20:np.sqrt(.5)}
    labels={k+t:(t if k==0 else max(0,t-1) if k==10 else 0) for k in state for t in range(T+1)}
    def stepped(v,f):
        return {k+1:x for k,x in v.items() if f(labels[k])}
    masks=[lambda n:True,lambda n:n==0,lambda n:n>=1]
    nodes=[(0,state)]
    arcs=[]
    i=0
    while i<len(nodes):
        t,v=nodes[i]
        if t<T:
            for f in masks:
                arcs.append((i,f,len(nodes)))
                nodes.append((t+1,stepped(v,f)))
        i+=1
    M=np.array([[v.get(k,0.) for _,v in nodes] for k in labels])
    G=[]
    for n in range(T+1):
        X=M[[v==n for v in labels.values()]]
        G.append(X.T@X)
    Z=sum(G)
    err=0.
    for i,f,a in arcs:
        for j,g,b in arcs:
            rhs=sum(G[k][i,j] for k in range(T+1) if f(k) and g(k))
            err=max(err,abs(rhs-Z[a,b]))
    assert err<1e-13
    for i,(t,_) in enumerate(nodes):
        assert sum(g[i,i] for g in G[t+1:])<1e-13
    print('B9-B12: label averaging; Gram transfer equalities',len(arcs)**2,'and finite support verified.')


if __name__=='__main__':
    spectral()
    markov()
    branch_check()
    branch_check(True)
    tangent()
    data_plan()
