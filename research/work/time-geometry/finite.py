"""Integer certificate for a radius-one ball, time window one, target proper duration two.
See finite.md for analytic estimates and index conventions. No floating point in certificate.
"""
from math import isqrt, factorial, comb
from fractions import Fraction as Fr
from itertools import combinations_with_replacement, islice
import numpy as np
N=20
W=10**6
Q=10**32
H=100
X=400
M=H*X
def atanpair(b):
    a=sum(Fr((-1)**j,(2*j+1)*b**(2*j+1)) for j in range(32))
    return a,a+Fr(1,65*b**65)
l,h=atanpair(5)
u,v=atanpair(239)
P=314159265358979323846264338327950
assert Fr(P,Q)<16*l-4*v<16*h-4*u<Fr(P+1,Q)
def kernel():
    # For theta=1/2000, choose c0=floor(Q*cos(theta)).
    a=sum(Fr((-1)**j,factorial(2*j)*(N*H)**(2*j)) for j in range(8))
    b=a+Fr(1,factorial(16)*(N*H)**16)
    c0=int(a*Q)
    assert int(b*Q)==c0
    # Fixed point recurrence, |cos error| <= 3*(N*M)^2/Q.
    c=[Q,c0]
    for _ in range(2,N*M+1):
        c.append(2*c0*c[-1]//Q-c[-2])
    s3=isqrt(3*Q*Q)
    sums=[Q]*N
    for i in range(1,M+1):
        den=(Q*(H**2+i*i)+s3*H*i)*i*i
        factor=Q*(N*H)**2*H**2
        wt=1 if i==M else 4 if i%2 else 2
        for j in range(N):
            z=2*c[j*i]-c[abs(j-1)*i]-c[(j+1)*i]
            sums[j]+=wt*(factor*z//den)
    # (3/pi) * Simpson = weighted sum/(pi*H)
    a=np.array([value*W//(P*H) for value in sums],dtype=np.int64)
    # Total error including floor <17e-6.
    i=np.arange(N)
    K=a[abs(i[:,None]-i[None,:])]
    assert np.all(K>17) and np.all(K<W-17)
    assert int(np.sum(K-17))*36 > W*N*N*25
    print("Mean Gram entries (millionths, +/- 17):",list(map(int,a)))
    return K
def certify(K):
    # |Z_i| <= 25. All matrix entries times W <= 10^6.
    # denominator <= N^2*25^4*W; numerator <= 6500^2*W*10000 < 2^63.
    n=N//2
    B=K[:n,:n]+K[:n,n:][:,::-1]+K[n:,:n][::-1,:]+K[n:,n:][::-1,::-1]
    it=combinations_with_replacement(range(10,26),n)
    lo=hi=10000
    total=0
    while True:
        t=list(islice(it,30000))
        if not t:break
        total+=len(t)
        z=np.asarray(t,dtype=np.int64)
        w=z*z
        base=100*N+2*np.sum((z-10)**2,axis=1)
        center=np.sum((w@B)*w,axis=1)
        radius=17*4*np.sum(w,axis=1)**2
        left=(base-14)**2*(W*10000)//(center+radius)
        right=(base**2*(W*10000)+(center-radius)-1)//(center-radius)
        if int(np.min(right))<hi:
            best=t[int(np.argmin(right))]
        lo=min(lo,int(np.min(left)))
        hi=min(hi,int(np.min(right)))
    assert total==comb(25,10)
    print('Sorted profiles:',total,'witness Z from edge to center:',best)
    print('Certified interval for E/(4*pi) in ten-thousandths:',lo,hi)
    assert 2500<lo<hi<3600
    assert hi-lo<80
    return lo,hi
if __name__=='__main__':
    certify(kernel())

