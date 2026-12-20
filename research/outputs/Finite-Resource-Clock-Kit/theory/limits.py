"""Independent directed Decimal checks of open ceilings. No scipy / external dependencies."""
from decimal import Decimal as D, localcontext,ROUND_FLOOR,ROUND_CEILING
from frontier import min_states
from fractions import Fraction
import sys

def bracket(m,ratio):
    if m==0:return D(0),D(0)
    if type(m)!=int or m<1 or m>10_000_000:raise ValueError("require 1..10^7 stages")
    R=Fraction(ratio)
    if not 1<R<=10**6 or max(R.numerator,R.denominator)>10**22:raise ValueError('unsupported ratio')
    # exp and ln are correctly rounded to nearest. Use one outward neighbor.
    with localcontext() as c:
        c.prec=48
        c.Emax=999999999; c.Emin=-c.Emax
        a,b=D(R.numerator),D(R.denominator)
        x=[]
        for mode,step in ((ROUND_FLOOR,c.next_minus),(ROUND_CEILING,c.next_plus)):
            c.rounding=mode
            u=step((a/b).ln())*m/(a-b)
            x.append((u*b,u*a))
        # Q(m,x) is decreasing. All terms positive.
        def Q(z,mode):
            c.rounding=mode
            term=z.copy_negate().exp()
            term=c.next_minus(term) if mode==ROUND_FLOOR else c.next_plus(term)
            total=term
            for j in range(1,m):
                term=term*z/j
                total+=term
            return total
        def diff(u,v,rounding):
            c.rounding=rounding
            return u-v
        lo=diff(Q(x[1][0],ROUND_FLOOR),Q(x[0][1],ROUND_CEILING),ROUND_FLOOR)
        hi=diff(Q(x[0][0],ROUND_CEILING),Q(x[1][1],ROUND_FLOOR),ROUND_CEILING)
        return lo,hi

def verify(r,accuracy,n):
    """Accuracy is a decimal or rational string. Return adjacent score enclosures."""
    v=2*Fraction(accuracy)-1
    if not 0<v<1 or n<2:raise ValueError("need a nontrivial threshold")
    low=bracket(n-2,r)
    high=bracket(n-1,r)
    if not Fraction(low[1])<v<Fraction(high[0]):
        raise ArithmeticError(f"could not certify minimal dimension {n}")
    # Results are exact fractions. Decimal output is just for display.
    return [(1+Fraction(z))/2 for z in (*low,*high)]

def rows():
    for ratio,p in [('20','0.91'),('20','0.95'),('20','0.98'),('20','0.99'),('20','0.999'),
                    ('2','0.91'),('1.5','0.91'),('1.2','0.91'),('1.1','0.91'),
                    ('1.05','0.91'),('1.01','0.91')]:
        n=min_states(1,float(ratio),float(p))
        bound=verify(ratio,p,n)
        yield ratio,p,n,f'{float(bound[1]):.13f}',f'{float(bound[2]):.13f}'
if __name__=='__main__':
    if len(sys.argv)==4:
        print(verify(sys.argv[1],sys.argv[2],int(sys.argv[3])))
    else:
        print('long_to_short,target,min_states,preceding_supremum_rounded,new_supremum_rounded')
        for row in rows():print(*row,sep=',')
