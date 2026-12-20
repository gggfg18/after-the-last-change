"""Exact rational path costs and independent interval covering for Y9 to Y14."""
from fractions import Fraction as Q
phi=(1+5**.5)/2
def displacement(x,q,eps):
    # Every more distant n already pays at least the direct cost x.
    best=x
    for n in range(-int(x/eps)-1,int(x/eps)+2):
        a=x-n*q
        for m in [int(a),int(a)-1,int(a)+1,0]:
            best=min(best,(abs(m)+abs(n))*eps+abs(a-m))
    return best
def coverage(q,eps,threshold):
    # Slopes L=1, test if the union of reachable intervals covers [0,1].
    pieces=[]
    for n in range(-int(threshold/eps)-1,int(threshold/eps)+2):
        r=threshold-eps*abs(n)
        if r<0:continue
        for m in range(int(-n*q)-2,int(1-n*q)+3):
            a=n*q+m;b=r-eps*abs(m)
            if b>=0:pieces.append((a-b,a+b))
    r=0
    for low,high in sorted(pieces):
        if low>r:return False
        r=max(r,high)
        if r>=1:return True
    return False
tests=0
for alpha in (phi,2**.5,3**.5,1.001+2**.5/10):
    z=alpha;a,b=0,1
    denom=[1]
    while denom[-1]<=640:
        z=1/(z-int(z));a,b=b,int(z)*b+a
        if b>denom[-1]:denom.append(b)
    for k in (20,40,80,160,320,640):
        eps=1/k**2
        j=max(i for i,x in enumerate(denom) if x<=k)
        small,large=denom[j:j+2]
        m=min(1/small,eps*large)
        assert not coverage(alpha,eps,m/4-1e-10)
        assert coverage(alpha,eps,6*m)
        tests+=1
for p,q in [(3,2),(5,3),(8,5),(13,8),(21,13),(34,21)]:
    # Exact rational resonance. m+n*p/q stays on the 1/q lattice.
    val=Q(1,2*q)
    assert abs(float(Q(p,q))-phi)<1/q**2
    for n in range(-4*q,4*q+1):
        assert min(abs(val-(m+Q(n*p,q))) for m in range(-int(n*p/q)-2,-int(n*p/q)+3))>=val
    assert displacement(val,Q(p,q),Q(1,1000))==val
print("Y9–14: bounds verified at",tests,"scale/ratio pairs and six exact half-period witnesses")
