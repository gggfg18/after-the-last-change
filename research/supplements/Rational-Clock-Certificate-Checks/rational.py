"""A rational four-state clock and a one-sided proof of its strict advantage.
Python 3.10+, no dependencies. Inputs are exact. No use of floats, exp or log.
This checks the example and the perturbation estimates in the companion note.
"""
from fractions import Fraction as F
from math import factorial

def check(label, cond):
    if not cond:
        raise ArithmeticError(label)
    print("PASS", label)

def low(x, n=25):
    """Odd-degree Taylor polynomial below exp(x) for all real x."""
    x = F(x)
    if n%2 != 1:
        raise ValueError('need odd n')
    y = F(1)
    for j in range(n,0,-1):
        y = 1+x*y/j
    return y

def upper(x,n=25):
    v=low(-F(x),n)
    if v<=0:
        raise ValueError("positive denominator required")
    return 1/v

def ident(i,j):
    return int(i==j)

def rowmul(x,T):
    return [sum(a*b for a,b in zip(x,col)) for col in zip(*T)]

def show(x, digits=22):
    n=x.numerator*10**digits//x.denominator
    return str(n//10**digits)+'.'+str(n%10**digits).zfill(digits)

b=F('0.280744686708')
u=F(63,40)
g=F('0.36869547604148')
pi=[F(n,630000) for n in [44,82,235415,394459]]
mu=[F(n,10**8) for n in [14258,26060,74216686,25742996]]
check('positive laws, exact normalization', min(pi+mu)>0 and sum(pi)==sum(mu)==1)
L=[[F(0)]*4 for _ in range(4)]
for i,k in enumerate((F(82),F(302),F(3951,4000))):
    L[i][i+1]=k
    L[i+1][i]=k*pi[i]/pi[i+1]
for i in range(4):
    L[i][i]=-sum(L[i])
check('stationary and reversible generator',rowmul(pi,L)==[0]*4 and
      all(sum(row)==0 for row in L) and all(pi[i]*L[i][j]==pi[j]*L[j][i] and
               (i==j or L[i][j]>=0) for i in range(4) for j in range(4)))
# Rational proposed strict upper bounds for log(mu_i / pi_i).
log_bounds=list(map(F,['0.71367815217467','0.69423195782994',
                       '0.68618872287414','-0.88880298235232']))
check('four componentwise strict log bounds', all(low(h)*p>x for h,p,x in zip(log_bounds,pi,mu)))
cost_cap=sum(x*h for x,h in zip(mu,log_bounds))
check('initial cost strictly less than b',cost_cap < b)
# G = log(z) - 1 + 1/z with z = (exp(u)-1)/u >= 1.
zu=F('2.432216900387479')
lu=F('0.888803146141674')
check('binary exponential moment upper bound',
      zu>1 and 1+u*zu>upper(u) and low(lu)>zu and b+lu-1+1/zu < u*g)
# d=(19/20) * 20^(-1/19) for s=.1 and ell=2.
dl=F('0.81142492185336')
dh=F('0.81142492185337')
check('d bracket at ell=2',20*dl**19<F(19,20)**19<20*dh**19)
upper2=(1+dh*g)/2
check('binary upper bound',upper2<F('0.6495843489174'))
# A one-sided lower matrix suffices. Uniformize with rate 350.
# W >= 0 is stochastic; P_{1/350} >= P25(-1)*sum_{j=0}^22 W^j / j!.
W=[[ident(i,j)+x/350 for j,x in enumerate(row)] for i,row in enumerate(L)]
check('stochastic W',all(min(row)>=0 and sum(row)==1 for row in W))
T=[]
for i in range(4):
    work=[F(ident(i,j)) for j in range(4)]
    sums=work.copy()
    for k in range(1,23):
        work=rowmul(work,W)
        sums=[a+y/factorial(k) for a,y in zip(sums,work)]
    T.append([low(-1)*a for a in sums])
check('substochastic lower matrix', all(min(row)>=0 and sum(row)<1 for row in T))
# Every subsequent floor is toward zero on nonnegative quantities.
scale=10**24
A=[[int(scale*x) for x in row] for row in T]
v=[int(x*scale) for x in mu]
for j in range(1,701):
    v=[x//scale for x in rowmul(v,A)]
    if j==35:
        short=list(map(lambda n:F(n,scale),v))
long=[F(n,scale) for n in v]
lower4=(sum(short[:3])+long[3])/2
check('direct strict lower bound for four states',lower4>F('0.6495843489185'))
check('strict separation at the same budget',lower4-upper2>F('1.1e-12'))
print('cost <',show(cost_cap+F(1,10**22)))
print('A2 <',show(upper2+F(1,10**22)))
print('A4 >=',show(lower4))
print('A4 - A2 >',show(lower4-upper2))
# Optional robustness certificate for 1.999999 <= ell <= 2.000001, s=.1.
# d'(2) = r* d(2)/19, r*=log(20)/1.9.
rl,rh=F('1.5767011966'),F('1.5767011967')
check('r bracket at 2', upper(rl*F('1.9'),35)<20<low(rh*F('1.9'),35))
miss=1-sum(long)
check('missing mass nonnegative and tiny',0<=miss<F('1e-16'))
derlo=L[2][3]*long[2]+L[3][3]*(long[3]+miss)
derhi=L[2][3]*(long[2]+miss)+L[3][3]*long[3]
check('derivative bracket at 2',derlo-g*rh*dh/19 > -F('4e-7') and
      derhi-g*rl*dl/19 < F('4e-7'))
check('weighted norm of mu/pi below 2',sum(x*x/y for x,y in zip(mu,pi))<4)
check('second derivative bound for last-state probability',
      2*(2/(low(1)*F('1.99')))**2 < F('.3'))
check('elementary bounds for second derivative of d',
      low(F('1.99')*F('1.57'),35)>20 and
      F('1.6')*F('2.001')-1<F('2.21') and
      (F('1.6')-1/F('2.001'))/F('1.899')<F('.6') and
      (F('1.6')**2+F('2.21')*F('.6'))/20<F('.2'))
check('Taylor error cannot close the gap',
      (F('.3')+g*F('.2'))/2 < F('.2') and
      F('1.1e-12')-F('2e-7')*F('1e-6')-F('.1')*F('1e-12')>F('7e-13'))
print('All rational checks passed.')

