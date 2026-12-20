"""Rational enclosures for H1 and checks of uniform constants."""
from fractions import Fraction as Q
d=Q(3,100);s=Q(24,10)*d;x=Q(4,3)*d**2;c=1-x
def log_bounds(y):
    z=(y-1)/(y+1)
    n=40
    a=2*sum(z**(2*i+1)/(2*i+1) for i in range(n))
    b=2*abs(z)**(2*n+1)/((2*n+1)*(1-z*z))
    return a-b,a+b
l,r=log_bounds(Q(4));m,n=log_bounds(c)
assert Q(1,2)+Q(8,10)*d/(r+Q(52,10)*d)>Q(5155,10000)
assert 1-(1+m)*c*c*(l-2*s+2*m)/(2*(r-s))<Q(5301,10000)
print('H1, d=0.03',float(Q(1,2)+Q(8,10)*d/(r+Q(52,10)*d)),float(1-(1+m)*c*c*(l-2*s+2*m)/(2*(r-s))))
assert 4*x/(1-x*x)<d*Q(161,1000)
assert 1/(1-Q(1415,1000)*d)**2<1+Q(305,100)*d
assert 2*Q(1414,1000)-5*d>=Q(2678,1000)
assert 1-s+s*s/2<=1-Q(3,2)*Q(1415,1000)*d
assert Q(305,10000)/(1-Q(305,10000)*d)+Q(161,1000)<Q(2,10)
assert Q(3,4)*Q(99,100)*2*Q(1414,1000)>Q(209,100)
assert Q(3,4)*Q(99,100)*Q(2678,1000)>Q(198,100)
assert Q(209,100)-Q(209,100)**2*d/2>Q(202,100)
assert Q(198,100)-Q(161,1000)-Q(2,10)>Q(16,10)
print('H2–H4 constants passed')
