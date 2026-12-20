"""Rational series audit for A1-A5, D1-D7 and a high precision short-window readout test."""
from fractions import Fraction as Q
from math import factorial
N=8
def mul(a,b):
    c=[Q(0)]*(N+1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b[:N+1-i]):
                if y:c[i+j]+=x*y
    return c
def compose(a,b):
    c=[Q(0)]*(N+1)
    for x in a[::-1]:
        c=mul(c,b)
        c[0]+=x
    return c
def series(mu,raw=False):
    b=[Q(1),Q(2)]
    y=[Q(0),Q(1)]
    for i in range(N-1):
        b.append((3*mul(b,b)[i]+int(i==0))/((i+1)*(i+2)))
        y.append(-mu*mul(b,y)[i]/(2*(i+1)*(i+2)))
    A=[Q(1)]
    for i in range(1,N):
        # A=K(s)/s
        A.append((2*y[i+1]/(i+2)-mul(A,A)[i])/2)
    K=[Q(0)]+A
    if raw:return K,y
    odd=[v*(i%2) for i,v in enumerate(K)]
    v=[Q(0),Q(1)]
    for i in range(2,N+1):
        v.append(-compose(odd,v)[i])
    return compose(K,v)
def polynomial(i,values):
    a=[Q(0)]
    for j in range(i//2+1):
        p=[values[j][i]]
        for k in range(i//2+1):
            if j!=k:p=mul(p,[Q(-k,j-k),Q(1,j-k)])
        a=[x+y for x,y in zip(a+[Q(0)]*N,p)]
    return a[:i//2+1]
values=[series(j) for j in range(5)]
assert polynomial(4,values)==[0,-Q(1,60),0]
assert polynomial(6,values)==[0,-Q(1,210),-Q(23,20160),0]
assert polynomial(8,values)==[0,-Q(1,560),-Q(1,1080),-Q(59,645120),0]
a,b,c,e,f=Q(2,7),Q(23,336),Q(3,28),Q(1,18),Q(59,10752)
assert c/a**2==Q(21,16)
assert e-2*b*c/a==Q(17,4032)
assert f-c*b*b/a**2==-Q(19,28672)
assert e-2*b*c/a+2*(f-c*b*b/a**2)>0
# Degree of K_i or of its invariant is at most floor((i-1)/2) by induction.
rawvalues=[series(j,True)[0] for j in range(5)]
for i in [3,5,7]:
    h=polynomial(i,rawvalues)
    assert sum(map(abs,h))<Q(3,100)
    print('K',i,list(map(str,h)))
u=Q(126,100);M=Q(3,100);v=Q(1,10);w=Q(16,100);l=Q(26,100)
assert u**3>2 and M*(u+u**3)<v
assert M*(u+3*u**2*v+u**5)<w
assert M*(u+3*u**2*w+3*u*v**2+u**7)<l and l*factorial(7)<10**6
def cross(m):
    return (a-b*m)**3-(a+b)**3*m**2
lo,hi=Q(1,2),Q(1)
assert cross(lo)>0>cross(hi)
for _ in range(80):
    p=(lo+hi)/2
    if cross(p)>0:lo=p
    else:hi=p
print('A4 matched p',float(lo),'rational width',float(hi-lo))
assert cross(lo)>0>cross(hi)
print('A and D3 rational checks passed')

# High precision illustration. Only the computations above are exact certificates.
from decimal import Decimal as F, getcontext
getcontext().prec=90
def prod(a,b,degree):
    out=[F(0)]*(degree+1)
    for i,x in enumerate(a):
        if not x:continue
        for j,y in enumerate(b[:degree+1-i]):
            out[i+j]+=x*y
    return out
def comp(a,b,degree):
    c=[F(0)]*(degree+1)
    for item in reversed(a):
        c=prod(c,b,degree)
        c[0]+=item
    return c
def mode(k,m,n):
    b=[F(1),F(k*2)];y=[F(0),F(1)]
    for i in range(n-1):
        b.append((3*prod(b,b,n)[i]+int(i==0))/((i+1)*(i+2)))
        y.append(-m*prod(b,y,n)[i]/(2*(i+1)*(i+2)))
    return y
def evalp(co,x):
    t=F(0)
    for v in co[::-1]:t=t*x+v
    return t
def matrixsolve(A,b):
    a=[row[:]+[v] for row,v in zip(A,b)]
    n=len(b)
    for i in range(n):
        pivot=max(range(i,n),key=lambda j:abs(a[j][i]))
        a[i],a[pivot]=a[pivot],a[i]
        a[i]=[val/a[i][i] for val in a[i]]
        for j in range(n):
            if j!=i:a[j]=[v-a[j][i]*w for v,w in zip(a[j],a[i])]
    return [r[-1] for r in a]
def phi(L,m):
    z=[F(0),L[0].sqrt()]
    for j in range(1,m+1):
        z.append((2*L[j]/(j+2)-prod(z,z,m+2)[j+2])/(2*z[1]))
    odd=[v*(i%2) for i,v in enumerate(z)]
    inv=[F(0),1/z[1]]
    for j in range(2,m+2):
        inv.append(-comp(odd,inv,m+1)[j]/z[1])
    r=comp(z,inv,m+1)
    if m==3:return -r[4]
    if m==5:return -(r[6]-2*r[4]/(7*L[0]))
    return -r[4]*(r[4]*r[8]-21*r[6]**2/16)
def fit(xs,ys,m):
    mat=[[F(1)]+[x**i for i in range(2,m+1)] for x in xs]
    z=matrixsolve(mat,ys)
    return [z[0],F(0)]+z[1:]
def raw(x,params,y):
    c,s1,s3,s5,s7=params
    s=s1*x+s3*x**3+s5*x**5+s7*x**7
    sprime=s1+3*s3*x**2+5*s5*x**4+7*s7*x**6
    return c*c*evalp(y,s)*sprime/x
d=F('1e-10')
count=0
for m in [3,5,7]:
    for k in [-1,1]:
        for mu in map(F,('0.5','1.25','2','-0.5','-1.25','-2')):
            if m==3 and mu<0:continue
            y=mode(k,mu,20)
            for s1 in map(F,('0.7','1','1.7')):
                if m==5 and s1!=1:continue
                params=(F('1.3'),s1,F('0.21'),F('-0.25'),F('.001'))
                xs=[i*d/m for i in range(1,m+1)]
                vs=[raw(x,params,y) for x in xs]
                L=fit(xs,vs,m)
                assert k*phi(L,m)>0,(k,m,mu)
                count+=1
print('D2 correct field signs from short-window amplitude samples:',count)
# D7 leading interpolation bias for a monomial.
for m in [3,5,7]:
    xs=[F(i)/(m-1) for i in range(1,m)]
    z=fit(xs,[x**m for x in xs],m-1)
    factor=sum(xs)-1/sum(1/x for x in xs)
    assert factor>0 and abs(z[-1]-factor)<F('1e-75')
print('D7 leading interpolation coefficients passed')
