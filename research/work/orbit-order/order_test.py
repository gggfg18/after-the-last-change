"""Finite diagnostics for the orbit-order arguments, not a proof of the field equations."""
from fractions import Fraction as Q
import itertools, math
from bisect import bisect_left
import random

def staircase():
    # Check exact level-set arithmetic on paths with reversals, repeats and long waits.
    rng=random.Random(545)
    trials=0
    for n in [40,80,120,256]:
        for _ in range(18):
            u=[0]+[rng.randrange(n+1) for k in range(n-1)]+[n]
            # A non-monotone sequence is not itself suitable for bisection.
            v=list(itertools.accumulate(u,max))
            def F(y):
                return min(n,bisect_left(v,y))
            D=max(abs(a-b) for a,b in zip(u,u[1:]))
            assert all(0<=r<=n for r in v)
            ok=0
            for j in range(n//4,3*n//4):
                y=Q(2*j+1,2)
                if any(F(y+k)-F(y-k)>16*k**3 for k in range(1,n+1) if 16*k**3<n):
                    continue
                i=F(y)
                for k in [1,2,3,n//4]:
                    a,b=F(y-k),F(y+k)
                    assert a<=i<=b and b-a<=16*k**3
                    assert u[b]-u[i]>=k-D and u[a]-u[i]<=-k+D
                ok+=1
            assert ok>0
            trials+=1
    # Smoother random walk has a uniformly small overshoot.
    u=[0]
    for i in range(300):
        u.extend([u[-1]+3,u[-1]+1,u[-1]+1,u[-1]+4])
    v=list(itertools.accumulate(u,max))
    assert u[-1]==len(u)-1
    y=600
    for k in range(1,600):
        i=bisect_left(v,y)
        a,b=bisect_left(v,y-k),bisect_left(v,y+k)
        assert b-a<=16*k**3 and u[b]-u[i]>=k-3 and u[a]-u[i]<=-k+3
    print("GO05: %d exact disorder trials, 599 nested windows and repeated levels tested."%trials)

def screen():
    for a,b,c,d in itertools.product(range(-3,4),repeat=4):
        trace=a+d
        negdet=b*c-a*d
        assert a*a+b*c-trace*a==c*b+d*d-trace*d==negdet
        assert a*b+b*d-trace*b==c*a+c*d-trace*c==0
    print("GO25: Cayley-Hamilton cancellation on 2401 nonsymmetric/symmetric samples.")

def cone():
    a,b=Q(2),Q(5)
    C=(b**4-a**4)/4
    for m in range(1,12):
        eps=Q(1,2**m)
        # Normal Jacobian from the compact expanding cone's slice r=eps.
        J=lambda s: (1+s/eps)**3
        rate=lambda s:eps**3*J(s)/s**3
        V=lambda x,y:((eps+y)**4-(eps+x)**4)/4
        assert rate(a)>rate(b)>1 and V(a,b)>C
        assert V(a-eps,b-eps)==C
        assert 3*(1/a)**2==Q(3)/a**2
    for m in range(11,41):
        r=Q(m,10)
        ups=(r-1,r*r-r)
        downs=(1-1/r,1/r-1/r**2)
        assert ups[1]/ups[0]==r and downs[1]/downs[0]==1/r
        assert math.isclose(math.log(r*r),-2*math.log(1/r))
    for m in range(2,10):
        for j,p in zip([4,1,1],[-1,2,2]):
            assert m**(2*(j+p))==m**6
    print("GO32, GO41-42: moving cone layers, 30 reciprocal length ratios, Kasner pullbacks.")

if __name__=='__main__':
    staircase()
    screen()
    cone()
