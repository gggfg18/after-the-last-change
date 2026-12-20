"""Rational certificate for the nominal 91% performance/cost bracket. No rates perturbed."""
from fractions import Fraction as Q
from certificate import generator,equilibrium,exp_sum,check

def row(r,M):
    return [sum(x*y for x,y in zip(r,col)) for col in zip(*M)]
def prob(mu,L,t,col=2):
    W=[[Q(i==j)+x/12 for j,x in enumerate(r)] for i,r in enumerate(L)]
    check(all(sum(z)==1 and min(z)>=0 for z in W),'W')
    total,err=exp_sum(12*t,100)
    val=mu[col];w=Q(1);x=mu
    for k in range(1,101):
        w*=12*t/k
        x=row(x,W)
        val+=w*x[col]
    return val/(total+err), (val+err)/total
def logbox(x):
    # Positive series with geometric remainder after powers of two scaling.
    check(x>0,'log positive')
    def local(y):
        z=(y-1)/(y+1)
        check(0<=z<=Q(1,3),'log series range')
        a=z;p=0
        for i in range(36):
            p+=a/(2*i+1)
            a*=z*z
        return 2*p,2*p+2*a/(73*(1-z*z))
    k=0
    while x>2:x/=2;k+=1
    while x<1:x*=2;k-=1
    a,b=local(x)
    z=[k*v for v in local(Q(2))]
    return a+min(z),b+max(z)
def certify():
    mu=[Q('0.9927'),Q('0.00723'),Q('0.00007')]
    rates=tuple(map(Q,('3.055','4.183','6.662','.2516')))
    pi=equilibrium(rates);L=generator(rates)
    check(sum(mu)==1 and sum(pi)==1 and min(pi)>0,'laws')
    check(all(pi[i]*L[i][j]==pi[j]*L[j][i] for i in range(3) for j in range(3)),'balance')
    s=prob(mu,L,Q('.1'));l=prob(mu,L,Q(2))
    check((1+l[0]-s[1])/2>Q('.91000252'),'nominal 91%')
    check(sum(x*logbox(x/y)[1] for x,y in zip(mu,pi))<Q('3.006265'),'budget')
    # D*(v) >= uv - log z + 1 - 1/z, z=(exp u-1)/u.
    u=Q('5.90678')
    def dual(u):
        a,tail=exp_sum(u)
        z=(a+tail-1)/u
        return u*Q('.82')-logbox(z)[1]+1-1/z
    val=dual(u)
    check(val>Q('1.69948') and logbox(Q(247))[1]<4*val,'no fourth separated window')
    check(val*(1+2/(19-logbox(Q(20))[0]))>Q('1.91186'),'universal budget floor')
    fixed=generator((Q(3),Q(1,2),Q(4),Q(1,10)))
    start=[Q(1),Q(0),Q(0)]
    def tv(t):
        l=prob(start,fixed,t+Q('1.9'));s=prob(start,fixed,t)
        return l[0]-s[1],l[1]-s[0]
    check(tv(Q('.191993'))[0]>Q('.82')>tv(Q('.191994'))[1],'fixed age bracket')
    return ('PASS   1.91186 < minimum budget (infimum) < 3.006265. Nominal times, no tolerances.\n'
            'PASS   Nominal C readout crosses 91% between 191993 and 191994 us. At most 3 separated windows for B=ln(247).')
if __name__=='__main__':print(certify())
