"""Run with python verify.py after extracting the archive. Standard library only."""
from math import pi, sqrt, exp, log, isclose, cos, sin, dist
from random import Random
import field_check as field
import thermometry as fit


def require(condition, note):
    if not condition:
        raise AssertionError(note)


def check_cone():
    rng = Random(1412)
    # U = 1, azimuth zero, position parallel to the first axis without loss of generality.
    cases = [(0.5, 0), (0.3, 0), (0.1, pi), (0.6, pi), (0.8, pi)]
    cases += [(rng.random(), pi*rng.random()) for _ in range(10000)]
    crossings = []
    for r, alpha in cases:
        cx, cy = cos(alpha), sin(alpha)
        u = (1-r*r)/(2*(1+r*cx))
        gap = lambda v: dist((r+cx*v,cy*v), (0,0)) - (1-v)
        require(0 < u <= (1+r)/2+1e-12 and u < 1, 'Exit outside its domain')
        require(abs(gap(u)) < 5e-12 and gap(u/2)<0 and gap((1+u)/2)>0, 'Exit crossing failed')
        crossings.append(u)
    require(all(isclose(x,y,abs_tol=1e-12) for x,y in
                zip(crossings[:5], (.25,.35,.55,.80,.90))), 'Plot values')
    print('First five exit times:', [round(x,3) for x in crossings[:5]])
    print('Exit checks passed:',len(cases))


def check_density_and_time():
    zeta3 = 1.202056903159594
    coef=8*zeta3/(3*pi)
    print('N coefficient and theta at mean one:',coef,coef**(-1/3))
    print('Necessary theta for 51% vs vacuum (rounded bound):', (.02/279)**.25)
    print('Standard temperatures at z=0.88582 and 6.34:',[fit.T0*(1+z) for z in (.88582,6.34)])
    print('Two dates: theta=0.05, a ratio=2; max success %.10f%%' %
          (50+50*279*.05**4*(1+2**-4)))
    # In exactly exponential expansion, H and H t are dimensionless in these units.
    for t in (0,1,10,25,60,100):
        require(isclose(exp(-(t+log(2)))/exp(-t), .5, rel_tol=5e-13), 'Doubling time')
    for i in range(1,1001):
        n=i/200
        # Exact half trace norm of the state averaged over +/- displacement vs vacuum.
        odd=(1-exp(-2*n))/2
        actual=(odd+sqrt(odd*odd+2*(1-exp(-n))**2))/2
        require(actual<=(1+1/sqrt(2))*n, 'Displacement bound')
    require(278 < field.UPPER < 279, 'Numerical upper coefficient')


def check_fit():
    rows=fit.read_bins()
    for correlated, ref in ((False,(.010283,-.006698,.027350,15.146976,15.512962)),
                            (True,(.014489,-.007414,.036553,15.054996,15.491504))):
        cost=lambda beta:fit.chi2(beta,rows,correlated)
        best=fit.minimum(cost)
        values=(best,fit.crossing(cost,best,-1),fit.crossing(cost,best,1),cost(best),cost(0))
        require(all(abs(a-b)<.0000007 for a,b in zip(values,ref)), 'Temperature fit')
        fit.report(rows,correlated)
    print('Table fit checks passed.')


if __name__ == '__main__':
    check_cone()
    check_density_and_time()
    check_fit()
    field.main()
