"""A lower certificate for success at ALL real ages in [1,1024].
Only nonnegative integers and rational arithmetic are used to certify it.
Time is in years. The event excludes any visit to a wrong level."""
from fractions import Fraction as F
N=285
Q=1<<112
q=F(5119,5000)
y=[F(3,4)*(q**i-1) for i in range(N+1)]
g=[min(F(512),max(F(2),F(213,200)*s-F(1,20))) for s in y]
right=[(2-F(1,1<<i))/(y[i+1]-y[i]) for i in range(N)]+[F(0)]
left=[F(0)]+[f/2 for f in right[:-1]]
rates=[x+y for x,y in zip(left,right)]
assert right[0]>0 and all(2*left[i+1]==right[i] for i in range(N))
def floorq(x):return (x.numerator*Q)//x.denominator
def expbelow(x):
    # (1-x/2^48)^(2^48) <= exp(-x); all roundings are downward
    assert 0<=x<=8
    z=floorq(1-x/(1<<48))
    for _ in range(48):z=z*z//Q
    return z
def advance(v,L,D,U,x):
    # row probabilities, with D the diagonal. Off-interval flux is killed.
    mu=floorq(x)
    fact=expbelow(x)
    total=[p*fact//Q for p in v]
    w=total[:]
    n=len(w)
    for j in range(1,61):
        nxt=[D[i]*w[i] for i in range(n)]
        for i in range(n-1):
            nxt[i]+=L[i+1]*w[i+1]
            nxt[i+1]+=U[i]*w[i]
        den=j*Q*Q
        w=[z*mu//den for z in nxt]
        total=[a+b for a,b in zip(total,w)]
        if not any(w):break
    return total
def lower():
    stops=sorted({F(0)}|{F(1<<i) for i in range(11)}|{x/2 for x in g}|{2*x for x in g})
    v=[Q]+[0]*N
    count=0
    for s,t in zip(stops,stops[1:]):
        if s==0:lo,hi=0,N+1
        else:
            ok=[i for i in range(N+1) if t<=2*g[i] and g[i]<=2*s]
            assert ok==list(range(ok[0],ok[-1]+1))
            lo,hi=ok[0],ok[-1]+1
        nu=max(rates[lo:hi])
        assert nu>0
        L=[floorq(r/nu) for r in left[lo:hi]]
        U=[floorq(r/nu) for r in right[lo:hi]]
        D=[floorq(1-r/nu) for r in rates[lo:hi]]
        x=(t-s)*nu
        pieces=1+x//8
        count+=pieces
        w=v[lo:hi]
        for _ in range(pieces):w=advance(w,L,D,U,x/pieces)
        assert sum(w)<=sum(v)
        v=[0]*lo+w+[0]*(N+1-hi)
        if t.denominator==1 and (int(t)&(int(t)-1))==0:
            print('age',int(t),'lower parts per billion',sum(v)*10**9//Q)
    print("cuts",len(stops),"pieces",count,"dimension bits",N+1)
    return sum(v)
if __name__=='__main__':
    num=lower()
    print("lower",num,"/",Q)
    assert 1000*num>951*Q
