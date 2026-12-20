"""Recheck the local manuscript's two-level example, heat exchange and equilibrium clock."""
from math import exp, expm1, sqrt, log, isclose
from random import Random
from check_bound import h,info_floor
def need(x):
    if not x:
        raise AssertionError("Extension check failed")

def run():
    up=-expm1(log(.05)/1000)
    accuracy=.5+sqrt(up*(1-up))
    need(isclose((1-up)**1000,.05) and abs(accuracy-.55461)<.00001)
    print("1000 ground-state outcomes: upper p, upper half-period accuracy",up,accuracy)
    print("p = 1/4: pure and dephased",.5+sqrt(3)/4,.5)
    rng=Random(12345)
    for _ in range(1000):
        a=[rng.random() for i in range(12)]
        b=[rng.uniform(0,2) for i in range(12)]
        k=[rng.uniform(.5,4) for i in range(12)]
        heat=sum(c*(y**4-x**4) for x,y,c in zip(a,b,k))/12
        need(sum(v**4 for v in b)/12<=(heat+max(k)*max(a)**4)/min(k)+1e-13)
    # Failure of using the lower coefficient on the signed net flux.
    # A=1, B^4 = 0 or 4, K=4 or 1, integrated average heat = -.5 <= Q=0.
    # A and B here are numerical inputs for the inequality, not a dynamical solution.
    need((-4+3)/2<0 and (0+4)/2>1 and (0+4)/2<=4)
    print("Radiative upper bound: 1000 positive-coefficient input lists and a signed-flux test.")
    for q in [.51,.75,.90,.99]:
        print('q, b_min',q,info_floor(2*q-1))
        need(isclose(log(2)-h(q),info_floor(2*q-1)))
    print("Telegraph clock p(same)",[(t,(1+exp(-2*t))/2) for t in [.1,.5,1,2]])
if __name__=='__main__':
    run()
