"""Independent rational checks of the scalar bounds in sections 2-7.
The same inequalities work for s=1/10 and 1.999999 <= ell <= 2.000001.
No finite sampling of Markov chains or of waiting times.
"""
from fractions import Fraction as F

def check(label,value):
    if not value:
        raise ArithmeticError(label)
    print('PASS', label)

def floor_exp(x):
    """For x >= 0 use a positive polynomial. For x < 0 use a reciprocal
    of a series upper bound. Valid for |x| < 66 here."""
    x=F(x)
    v=F(1)
    term=F(1)
    for j in range(1,65):
        term*=abs(x)/j
        v+=term
    if x>=0:
        return v
    if abs(x)>=66:
        raise ValueError('Taylor bound domain')
    return 1/(v+term*abs(x)/65/(1-abs(x)/66))

def ceil_exp(x):
    return 1/floor_exp(-F(x))

s=F('.1')
l0,l1=F('1.999999'),F('2.000001')
rl,rh=F('1.57'),F('1.6')
dl,dh=F('.811'),F('.812')
check('1.57 < r* < 1.6 throughout',
      ceil_exp(rl*(l1-s)) < l0/s and floor_exp(rh*(l0-s)) > l1/s)
# d(ell) = max_r (e^(-sr) - e^(-ell r)), Lipschitz with constant
# max r exp(-ell r) <= 1/(e*l0) < 1, and d(2)^19=(19/20)^19/20.
eps=F('.000001')
check('uniform d range',l0>1 and 20*(dl+eps)**19 < F(19,20)**19 < 20*(dh-eps)**19)
check('H < .46',1/(floor_exp(1)*dl)<F('.46'))

U,C,rho,B=map(F,['1.5751','1.0069','.5251','.627'])
EUlo,EUhi=floor_exp(U),ceil_exp(U)
qlo=1/U-1/(EUlo-1)
plo=qlo*EUlo/(1+qlo*(EUlo-1))
check('q(U) > .373',qlo>1-B)
check('budget endpoint',floor_exp(U*plo-F('.2807769599225888'))>(EUhi-1)/U)
check('C and rho',2*(1-1/EUlo)/U>C and U/3<rho)
check('gap reserve',U/2<F('.79') and
      (floor_exp('-.79')-1+F('.79'))/F('.79')**2>F('.39') and
      2*C*F('.39')>F('.75'))
check('singleton and geometric conditions',U*F('.46')<1 and rho*F('1.46')<1)
check('reverse order discriminant',(1-C*(rho+F('.5')))**2-2*C*rho*(C-1)<F('-.006'))
check('square factor',F('.75')*(1-rho*F('.46'))>rho and 1/(1-rho*F('.46'))<F('1.32'))
check('quadratic absorption',C**2*rho**2/6*F('1.32')*F('1.46')<F('.092')<C*rho*B/2)
gamma=F('.165')
check('linear coefficients',C*rho*B<F('.332') and 1-C/2-C*rho*B>gamma)
check('large c or h',C-1+min(F('.15'),gamma)>F('.332')*F('.46'))
check('R > 21 and r < 4',
      (floor_exp('-2.1')-ceil_exp(-21*l0))/dh>F('.15') and
      ceil_exp('-.4')/dl<F('.835'))
check('large R lower bound',(1-ceil_exp(-21*(l0-s)))/dh>F('1.2'))
check('peak derivative lower bound',4-rl<F('2.5') and
      1-ceil_exp(-F('2.5')*(l0-s))>F('2.5')*F('.39') and
      s*floor_exp('-.4')*F('.39')/(2*dh)>F('.12')**2)
check('slope absorption',F('.12')**2*gamma*F('.85')>F('.044')**2 and
      F('.332')*21/17**2<F('.025'))
check('end ranges',F('.332')*rh==F('.5312') and
      min((C-1+F('1.2')*floor_exp('-2.2'))*(21-rh),(C-1)*(80-rh))>F('.5312'))
check('tangent value',(C-1+F('1.2')*floor_exp('-6.9'))*(69-rh)>F('.546'))
factor=F('1.2')*(1-(69-rh)/10)
check('tangent slope and margin',factor<0 and
      -F('.00005')<C-1+factor*ceil_exp('-6.9') and C-1+factor*floor_exp('-6.9')<0 and
      F('.546')-11*F('.00005')>F('.5312'))
print('All constants verified. For the symbolic reductions see the accompanying proof.')

