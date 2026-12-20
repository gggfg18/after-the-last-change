"""Rational, infinite-horizon certificate for mixed trapping; stdlib only."""
from fractions import Fraction as F
from math import floor,ceil
def at(v,n):
    return v[n] if 0<=n<len(v) else 0
def terminal(X,N):
    A=[F(0)];B=[F(1)];C=[F(1)]
    for n in range(1,N+1):
        A.append(F(at(B,n-2)-at(A,n-2),n))
        B.append((A[n-1]-B[n-1]-(n-1)*C[-1])/n)
        C.append(B[-1]-(n-1)*C[-1])
    tail=F()
    for n in range(N+4):
        da=-(n-1)*at(A,n-1)+at(B,n-3)-at(A,n-3)
        db=-(n-1)*at(B,n-1)+at(A,n-2)-at(B,n-2)+at(C,n-1)-at(B,n-1)
        dc=-(n-1)*at(C,n-1)+at(B,n)-at(C,n)
        w=max(map(abs,(da,db,dc)))
        if w:
            assert n>=2
            tail+=F(w,(n-1)*X**(n-1))
    return [sum(F(c,X**n) for n,c in enumerate(P)) for P in (A,B,C)],tail
def advance(x,h,y,n):
    # polynomial trial p(x+u), 0 <= u <= h; x^3 times forward residual
    a,b,c=([v] for v in y)
    def coef(P,j,k): # (x+u)^j * P(u)
        return sum(at(P,k-i)*d for i,d in enumerate(((1,),(x,1),(x*x,2*x,1),(x**3,3*x*x,3*x,1))[j]))
    def residual(k):
        def deriv(P):
            return sum((k-i+1)*at(P,k-i+1)*d for i,d in enumerate((x**3,3*x*x,3*x,1)))
        j=at(a,k)-coef(b,1,k)
        l=coef(b,2,k)-coef(c,3,k)
        return (deriv(a)+j,deriv(b)-j+l,deriv(c)-l)
    for k in range(n):
        r=residual(k)
        for P,m in zip((a,b,c),r):P.append(F(-m,x**3*(k+1)))
    error=F()
    for k in range(n+4):
        norm=sum(map(abs,residual(k)))
        if k<n:assert not norm
        error+=F(norm*h**(k+1),(k+1)*x**3)
    out=[]
    for P in (a,b,c):
        u=sum(c0*h**i for i,c0 in enumerate(P))
        v=F(round(u*10**23),10**23)
        out.append(v)
        error+=abs(v-u)
    return out,error
def prove():
    p=[F(0),F(1),F(0)]
    X=64; x=F(1);error=F()
    while x<X:
        h=min(F(1),x/8,X-x)
        p,e=advance(x,h,p,30)
        error+=e
        x+=h
    g,tail=terminal(X,16)
    estimate=sum(x*y for x,y in zip(p,g))
    radius=error*max(map(abs,g))+tail
    print('Forward L1 error <= %.5g, tail <= %.5g (decimal display)'%(float(error),float(tail)))
    places=13
    scale=10**places
    lo=floor((estimate-radius)*scale);hi=ceil((estimate+radius)*scale)
    print('Exact lower and upper numerators',lo,hi,'denominator',scale)
    assert hi-lo<=2 and (lo,hi)==(5222537404463,5222537404464)
    assert error<F(127,10**23) and tail<F(201,10**18)
    return F(lo,scale),F(hi,scale)
if __name__=='__main__':prove()
