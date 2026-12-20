"""Checks for M1–M5. The analytic proofs are in memory.md."""
from fractions import Fraction as F
import itertools
import math

import numpy as np
from scipy.linalg import expm
from scipy.integrate import quad
from scipy.special import rel_entr


def divergence(x, y):
    return float(np.sum(rel_entr(x, y)))


def fixed_window():
    Q = np.array([[-7., 3., 4.], [1., -5., 4.], [5., 4., -9.]])
    start = np.array([0.6, 0.3, 0.1])
    T = 0.8
    end = start @ expm(T * Q)
    pairs = list(itertools.combinations(range(3), 2))
    def balance(t):
        p = start @ expm(t * Q)
        return sum((p[i] * Q[i,j] - p[j] * Q[j,i]) *
                   math.log(p[i] * Q[i,j] / (p[j] * Q[j,i])) for i,j in pairs)
    def reversed_jumps(t):
        p = start @ expm(t * Q)
        return sum(p[i]*Q[i,j]*math.log(Q[i,j]/Q[j,i])
                   for i,j in itertools.permutations(range(3), 2))
    cost = quad(balance, 0., T)[0]
    path = (start@np.log(start) - end@np.log(end)
            + quad(reversed_jumps, 0., T)[0])
    assert abs(cost - path) < 1e-12
    print('M1 entropy cost and path test', cost, path)
    for k in [2, 5, 12]:
        for a in [0.55, 0.95, 1.]:
            target=divergence([a,1-a],[1/k,1-1/k])
            for L in [2.,4.,8.,16.]:
                c=(1/k-a*math.exp(-2*L))/(1-math.exp(-2*L))
                z=c+(a-c)*math.exp(-L)
                assert 0<c<1 and abs(c+(a-c)*math.exp(-2*L)-1/k)<1e-14
                cost=divergence([a,1-a],[c,1-c])-divergence([z,1-z],[c,1-c])
                assert cost>target-1e-12
            assert abs(cost-target)<1e-11
    print('M2 exact uniformity at finite L and limiting cost verified.')


def report(random):
    # Conditional bridges do not contribute: for the equilibrium comparison
    # each bridge with specified endpoints is the same in both measures.
    pi = np.array([.5,.3,.2])
    start = np.array([.25,.6,.15])
    flow = np.array([[0.,.04,.12],[.04,0.,.03],[.12,.03,0.]])
    Q=flow/pi[:,None]
    Q-=np.diag(Q.sum(axis=1))
    P=expm(Q)
    dates=4
    records=[]
    joint=np.zeros((dates,3))
    for j in range(dates):
        for x in itertools.product(range(3), repeat=j+2):
            cond=1.
            ahead=1.
            back=1.
            for l in range(j+1):
                a,b=x[l:l+2]
                ahead*=P[a,b]
                back*=P[b,a]
                hit = a==b
                r=1. if l==dates-1 else (.7 if hit else .25) if random else float(hit)
                cond*=r if l==j else 1.-r
            if not cond:
                continue
            weight=start[x[0]]*ahead*cond
            joint[j,x[-1]]+=weight
            records.append((j,x[-1],cond,weight,back))
    q=joint.sum(1)
    assert abs(q.sum()-1)<1e-13
    path_cost=sum(w*math.log(w/joint[j,b]/g) for j,b,h,w,g in records)
    retained=divergence(joint,q[:,None]*pi[None,:])
    info=sum(w*math.log(h/q[j]) for j,b,h,w,g in records)
    if not random:
        assert abs(info+q@np.log(q))<1e-13
    else:
        assert info < -q@np.log(q)
    assert abs(path_cost + retained - divergence(start, pi) - info)<1e-12
    print('M3 randomized =', random, 'path cost, retained, information', path_cost, retained, info)


def jump_laws():
    rng=np.random.default_rng(90291)
    for k in range(4,9):
        for _ in range(5):
            pi=rng.uniform(.1,1,k)
            pi/=pi.sum()
            hidden=rng.uniform(0,1,(k,k))
            hidden+=hidden.T.copy()
            cp=np.zeros((k,k))
            for i,j in itertools.combinations(range(k-1),2):
                if rng.integers(2):
                    i,j=j,i
                cp[i,j]=rng.uniform(.05,1)
            C=cp/pi[:,None]
            R=cp.T/pi[:,None]
            rates=(C+R).sum(axis=1)
            A=pi@rates
            eta=pi[:-1]*rates[:-1]/A
            L=hidden/pi[:,None]
            L-=np.diag(L.sum(axis=1))
            H=np.diag(rates)-L
            U=np.linalg.solve(H,np.diag(rates))[:-1,:-1]
            assert np.allclose(U.sum(axis=1),1)
            assert np.allclose(U.T*eta,eta[:,None]*U)
            assert np.linalg.eigvalsh(eta[:,None]*U).min()>0
            for delta in [.19,.47,.81]:
                rho=(1+delta)/(1-delta)
                r=rho*rho
                gap=rho-1/rho
                z=math.log(rho)+gap/2
                J=delta*math.log(rho)
                for alpha in [1.7,5.,15.]:
                    tilt=C*math.exp(z/alpha)+R*math.exp(-z/alpha)
                    y=np.ones(k)
                    Y=A*(1+r)/2
                    for m in range(1,9):
                        y=np.linalg.solve(H,tilt@y)
                        f=cp.sum(axis=1)@(y**alpha)
                        g=cp.sum(axis=0)@(y**alpha)
                        s=f/(f+g)
                        logfactor=math.log(s+r*(1-s))+(alpha-1)*math.log(
                            s*math.exp((z-math.log(r))/(alpha-1))+
                            (1-s)*math.exp(-z/(alpha-1)))
                        assert math.log((f+r*g)/Y) <= logfactor+1e-10
                        assert logfactor <= delta*z-J+gap*gap/8/(alpha-1)+1e-10
                        Y=f+r*g
            for t in [-1.3,-.1,.1,.5,2.]:
                P=(C*math.exp(t)+R*math.exp(-t))[:-1,:-1]/rates[:-1,None]
                y=np.ones(k-1)
                for n in range(1,21):
                    y=P@(U@y)
                    assert eta@y<=math.cosh(t)**n*(1+1e-12)
            y=np.ones(k)
            for m in range(1,17):
                y=np.linalg.solve(H,C@y)
                for power in [2.01,3,4,7,10]:
                    z=power-1
                    bound=.5*(z**z/power**power)**m
                    lhs=(cp.sum(axis=0)@(y**power))/A
                    assert lhs<=bound*(1+1e-10)
    print('M4/M5 hidden channels, moment and signal tests passed.')
    print('W2/W3 tilted hidden-channel recursion and concavity bounds passed.')


def endpoint():
    lo=F('0.00051824832900874')
    hi=F('0.00051824832900875')
    assert (1+lo)**99 < F(20,19) < (1+hi)**99
    assert hi**99/2<F('2.743e-326')
    assert lo**99*(1-hi)/2 > F('2.741e-326')
    print('M5 exact rational bounds for a hundred steps verified.')


if __name__=='__main__':
    fixed_window()
    report(False)
    report(True)
    jump_laws()
    endpoint()
