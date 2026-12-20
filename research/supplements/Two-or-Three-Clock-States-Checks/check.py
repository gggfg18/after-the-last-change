"""Standalone numerical checks, Python 3.11+, standard library. Numerical tests are not proofs."""
from decimal import Decimal as D, getcontext
getcontext().prec = 65
one, zero = D(1), D(0)
s, ell = D('.1'), D(2)
kT = D('1.380649e-23') * 300
r = (ell/s).ln() / (ell-s)
def diff(rate):
    return (-rate*s).exp() - (-rate*ell).exp()
d = diff(r)
def phi(z):
    return ((z.exp()-1)-z)/z**2 if z else D('.5')
def binary(u):
    q = 1/u-1/(u.exp()-1)
    p = q*u.exp()/(1+q*(u.exp()-1))
    b = u*p-(1+q*(u.exp()-1)).ln()
    return q,p,b,(1+d*(p-q))/2
def root(f,lo,hi):
    lo,hi=D(lo),D(hi)
    assert f(lo)<0<f(hi)
    for _ in range(175):
        mid=(lo+hi)/2
        if f(mid)<0: lo=mid
        else: hi=mid
    return lo
def report(tag,*xs):
    print(tag,' '.join(f'{x:.16g}' for x in xs))
def dot(x,y):
    return sum(i*j for i,j in zip(x,y))
def dist(p,q):
    return sum(abs(x-y) for x,y in zip(p,q))/2
def rel(p,q):
    return sum(x*(x/y).ln() for x,y in zip(p,q) if x)
def check_rates(L,pi):
    for i in range(3):
        assert abs(sum(L[i]))<D('1e-51')
        for j in range(3):
            assert i==j or L[i][j]>=0
            assert abs(pi[i]*L[i][j]-pi[j]*L[j][i])<D('1e-51')
def evolve(L,p,t):
    # Uniformization: positive sum, independent of the spectral formulas.
    v=max(-L[i][i] for i in range(3))
    R=[[D(i==j)+L[i][j]/v for j in range(3)] for i in range(3)]
    mass=(-v*t).exp()
    total=[zero]*3
    for k in range(1000):
        total=[x+mass*y for x,y in zip(total,p)]
        if k>v*t and mass<D('1e-60'): break
        p=[dot(p,col) for col in zip(*R)]
        mass*=v*t/(k+1)
    assert abs(sum(total)-1)<D('1e-54')
    return total
def main():
    report('r*, d, 2-state ceiling',r,d,(1+d)/2)
    u0=root(lambda u:u/2+(-u).exp()-1,1,2)
    u55=root(lambda u:binary(u)[3]-D('.55'),'.01',1)
    for u in (u55,one,D('1.58'),u0):
        q,p,b,A=binary(u)
        report('u, q, p, b, B [J], A2',u,q,p,b,b*kT,A)
    q,p,b,A=binary(one)
    assert abs(rel([p,1-p],[q,1-q])-b)<D('1e-60')
    left=phi(1/d-1+q)
    right=1-(-one).exp()
    report('Small-budget condition: left and right',left,right)
    assert left<D('.629')<D('.632')<right
    u91=root(lambda u:binary(u)[1]-binary(u)[0]-D('.82'),1,10)
    b91=binary(u91)[2]
    report('91% lower b, lower B [J], feasible B [J]',b91,b91*kT,D(30).ln()*kT)
    assert D('1.69948')<b91<D('1.69950')
    # The 3-state clock on p. 1.
    L=[list(map(D,row)) for row in [(-3,3,0),(3,-10,7),(0,'.25','-.25')]]
    pi=[D(x)/30 for x in (1,1,28)]
    check_rates(L,pi)
    p0=[one,zero,zero]
    outcomes=[]
    for t in (s,ell):
        v=evolve(L,p0,t)
        outcomes.append(v)
        analytic=pi[2]*(1-(45*(-2*t).exp()-8*(-D('11.25')*t).exp())/37)
        assert abs(v[2]-analytic)<D('1e-54')
        report('A, B, C end probabilities',*v)
    A3=(1+outcomes[1][2]-outcomes[0][2])/2
    assert A3>D('.92')>D('.91')>(1+d)/2
    report('Example A3',A3)
    # Check the rare-state construction directly at u=1.58.
    u,R,t,ep=map(D,('1.58','70','.014','.01'))
    q,p,b,A=binary(u)
    beta=1-q
    a=1-diff(R)/d
    margin=u*a*phi(u*a*t)-(1-(-u).exp())
    report('Admissible t upper end, positive coefficient',r*beta/(R-r),margin)
    assert t<r*beta/(R-r) and margin>D('.00093')
    pi=[ep,q-ep,beta]
    g=[beta,beta,-q]
    h=[((q-ep)*beta/ep).sqrt(),-(ep*beta/(q-ep)).sqrt(),zero]
    st=t*(ep/((q-ep)*beta)).sqrt()
    ct=(1-st*st).sqrt()
    v=[x*ct+y*st for x,y in zip(g,h)]
    w=[y*ct-x*st for x,y in zip(g,h)]
    L=[[(-r*v[i]*v[j]-R*w[i]*w[j])*pi[j]/(q*beta) for j in range(3)] for i in range(3)]
    check_rates(L,pi)
    Y=[x*(1-a*st**2)+a*y*st*ct for x,y in zip(g,h)]
    def tilt(z):
        wt=[x*(z*y).exp() for x,y in zip(pi,Y)]
        return [x/sum(wt) for x in wt]
    z=root(lambda z:rel(tilt(z),pi)-b,'.01',2)-D('1e-18')
    mu=tilt(z)
    ps,pl=[evolve(L,mu,tau) for tau in (s,ell)]
    A3=(1+pl[2]-ps[2])/2
    assert zero<b-rel(mu,pi)<D('1e-16')
    assert abs(A3-(1+d*dot(mu,Y))/2)<D('1e-53')
    assert A3>A+D('1e-10')
    report('Witness z, b minus cost',z,b-rel(mu,pi))
    report('Two-state optimum, 3-state witness, gain',A,A3,A3-A)
    report('135 nW for 365 days [J]',D('135e-9')*365*86400)
    print('PASS')
if __name__=='__main__': main()
