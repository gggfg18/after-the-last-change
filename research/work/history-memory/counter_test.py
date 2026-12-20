"""v37 H2-H9: finite angular, readout and adversarial bounds for the counters.

The right hand sides use prescribed comparison outputs and synthetic errors
at the phase-equation level. The tests check finite consequences of the
assumptions in H; they do not simulate arbitrarily long cosmological time,
derive D's errors from a new trajectory, or model random physical noise.
"""
from itertools import product
from math import pi, sin, cos, log, exp, atan, tan, floor, sqrt
import numpy as np
from scipy.integrate import quad, solve_ivp


TAU = 2*pi
K = log(128.)
LAMBDA = 12/pi
CLOSED_BOUND = .15*exp(-LAMBDA)+.02
WIDTH = .4
W, C, R, B = .83, 2.30, 3.80, 5.25     # write, correct, residual, output
RHO = exp(-6.)
TOL = 2.e-10


def shape(u):
    return exp(1-1/(1-u*u)) if abs(u)<1 else 0.


def integral(f):
    return quad(f, -1., 1., epsabs=3.e-14, epsrel=3.e-14)[0]


NORM = integral(shape)
H = integral(lambda u:shape(u)*exp(-WIDTH*u))/NORM


def pulse(t, center):
    return shape((t-center)/WIDTH)/(WIDTH*NORM)


def mass(excess, center):
    # Integral of (1 + excess*exp(-theta)) times a translated pulse.
    return 1.+excess*exp(-center)*H


def flat(y):
    return exp(-1/y) if y>0. else 0.


def step(y):
    return flat(y)/(flat(y)+flat(1-y))


def platform(z, m):
    return 2*step(2*(z-m+.75))-1


def reset(e, h):
    # Closed form for the unforced sine correction in its own basin.
    assert abs(e)<.5
    return atan(exp(-6*h)*tan(pi*e))/pi


def h2():
    n = 16384
    j = np.arange(n)
    # Alternating summable errors, with allowance in the two blank regions.
    excess = RHO*np.exp(-j*TAU)
    kernel = H*exp(-W)
    eta = .8*excess*(1.-exp(-TAU))*(-1.)**j
    # Generate physical-type comparison outputs by E3's ideal pulse map.
    a, b = pi*sqrt(2)/100., pi+pi*sqrt(3)/100.
    sample = .5*(np.cos(np.arange(n+1)*a)+np.cos(np.arange(n+1)*b))
    change = np.abs(np.diff(sample))
    memory, previous, d = .8, -1.9, []
    for old, new in zip(sample, sample[1:]):
        memory = (memory+127*old)/128
        previous = previous/128**2+(127/128)*(new-memory)
        d.append(step((abs(previous)-.12)/.13))
    d = np.array(d)
    assert np.all((d==0.) | (change>.07))
    assert np.all((d==1.) | (change<=.31))
    assert np.any((d>0.) & (d<1.))
    total = .019+np.cumsum(1+kernel*excess+eta)
    selective = -.019+np.cumsum(d*(1+kernel*excess)-eta)
    raw = np.cumsum(d)
    envelope = .02+np.cumsum(kernel*excess+abs(eta))
    assert np.max(envelope)<.04
    assert np.all(abs(total-j-1)<envelope)
    assert np.all(abs(selective-raw)<envelope)
    for error in [-.1, .1]:
        assert np.all(np.rint(total+error)==j+1)
        lower = np.maximum(0,np.ceil(selective+error-.14))
        assert np.all(lower<=np.cumsum(change>.07))
    print("H2-H3: %d updates, max raw errors (T %.7g, N %.7g), envelope %.7g"
          %(n,max(abs(total-j-1)),max(abs(selective-raw)),max(envelope)))

    # Independent ODE check with a varying response through the write window.
    def response(t):
        return .5+.4*cos(2*t)
    def rhs(t, y):
        g = pulse(t,W)
        r = RHO*exp(-t)
        return [(1+r)*g+.8*r,(1+r)*g*response(t)-.8*r]
    out = solve_ivp(rhs,(0.,TAU),[.019,-.019],method='DOP853',
                    atol=1.e-14,rtol=3.e-13,max_step=.03)
    assert out.success
    exact_n = integral(lambda u:shape(u)*(1+RHO*exp(-W-WIDTH*u))
                       *response(W+WIDTH*u))/NORM
    expect = [.019+mass(RHO,W)+eta[0], -.019+exact_n-eta[0]]
    assert np.max(abs(out.y[:,-1]-expect))<TOL


def h7():
    # All possible error signs, not a typical-noise estimate.
    bounds = np.linspace(.003,.041,10)
    choices = np.array(list(product([-1,1],repeat=len(bounds))))
    worst = np.max(abs(np.cumsum(choices*bounds,axis=1)),axis=0)
    assert np.max(abs(worst-np.cumsum(bounds)))<1.e-14
    assert np.isclose(worst[-1],.22)
    n = np.arange(1,10001)
    excess = RHO*np.exp(-(n-1)*TAU)
    increment = 1+excess*H*exp(-W)
    for gain in (-.08,.001,.08):
        count = np.cumsum((1+gain)*increment)
        drift = count-n
        assert np.max(abs(drift-gain*n))<.002
        fail = np.nonzero(np.rint(count)!=n)[0][0]
        assert np.all(np.rint(count/(1+gain))==n)
        print("H7: gain %+.3f, first uncorrected failure at %d, final error %+.6f"
              %(gain,n[fail],drift[-1]))


def rhs_trial(n, bit, m, err, output, gain, pre, post, rho, distributed=False):
    """Independently integrate write + sine + noise + threshold, one revolution."""
    assert bit in (0,1) and abs(gain)<=.08 and abs(post)<=.02
    assert abs(err)<=.05 and abs(pre)<=.016
    goal = n+bit
    def rhs(t, state):
        z, signal = state
        h = 1+rho*exp(-t)
        g_w, g_c, g_b = pulse(t,W), pulse(t,C), pulse(t,B)
        extra = pulse(t,C+.1) if distributed else pulse(t,R)
        dz = h*((1+gain)*bit*g_w-6/TAU*g_c*sin(TAU*z))+pre*g_w+post*extra
        db = K*h*g_b*(platform(z,m)-signal)
        return [dz,db]
    out = solve_ivp(rhs,(0.,TAU),[n+err,output],method='DOP853',
                    max_step=.034,rtol=2.e-13,atol=1.e-14,dense_output=True)
    assert out.success
    z, signal = out.y[:,-1]
    e0 = err+bit*((1+gain)*mass(rho,W)-1)+pre
    assert abs(e0-err)<=.10 and abs(e0)<=.15
    assert abs(out.sol(C-WIDTH)[0]-goal-e0)<TOL
    after_write = out.y[0,out.t>=C-WIDTH]
    assert np.max(abs(after_write-goal))<.171
    assert abs(z-goal)<CLOSED_BOUND+TOL
    if not distributed:
        assert abs(z-goal-reset(e0,mass(rho,C))-post)<TOL
    target = 1 if goal>=m else -1
    expected = target+(output-target)*exp(-K*mass(rho,B))
    assert abs(signal-expected)<TOL
    assert np.max(abs(out.y[1]))<1.6
    assert all(platform(t,m)==target for t in out.y[0,out.t>=B-WIDTH])
    assert abs(signal-target)<.04
    assert target*(signal-.4*target)>0
    return abs(signal-expected), abs(z-goal)


def h6_h8():
    assert CLOSED_BOUND<.024<.05
    # Endpoints and asymmetric inputs, two integer thresholds, nonzero phase
    # errors during correction as well as after the correction has finished.
    results = []
    for n,bit,m in [(0,1,1),(0,0,1),(7,0,7),(7,1,9)]:
        for sign in (-1,1):
            for distributed in (False,True):
                results.append(rhs_trial(n,bit,m,.05*sign,-1.599*sign,.08*sign,
                                         .016*sign,.02*sign,RHO,distributed))
    print("H6/H8: %d phase integrations, output map residual %.3g, "
          "worst corrected error %.7g, universal bound %.7g"
          %(len(results),*np.max(results,axis=0),CLOSED_BOUND))
    # Single-pulse map, including both ends of the allowed error interval.
    discrepancies = []
    for e in [-.15,-.03,0.,.05,.15,.49,.51]:
        def rhs(t, y):
            return -(6/TAU)*(1+RHO*exp(-t))*pulse(t,C)*np.sin(TAU*y)
        sol = solve_ivp(rhs,(C-WIDTH,C+WIDTH),[e],method='DOP853',
                        max_step=.012,rtol=2.e-13,atol=1.e-14)
        assert sol.success
        dest = floor(e+.5)
        pred = dest+reset(e-dest,mass(RHO,C))
        discrepancies.append(abs(sol.y[0,-1]-pred))
        if e==.51:
            assert round(sol.y[0,-1])==1   # locked to the wrong integer
        if abs(e)<=.15:
            assert abs(sol.y[0,-1])<=abs(e)*exp(-LAMBDA)+TOL
    assert max(discrepancies)<TOL
    print("H8: sine map residual %.3g; e=0.51 went to the adjacent basin"
          %max(discrepancies))


def h9():
    # Repeated exact phase maps with quantized targets. Extra errors can be
    # injected on the same side every round, or change signs adversarially.
    nsteps = 32768
    i = np.arange(nsteps)
    bits = (((i*17)%31)<13).astype(int)
    thresholds = np.array([1,2,17,1024,10000,40000])
    cases = [(gain,sign) for gain in (-.08,0.,.08) for sign in (-1.,0.,1.)]
    max_error = max_display = 0.
    for stream in (bits, np.ones(nsteps,dtype=int)):
        counts = np.cumsum(stream)
        targets = np.where(counts[:,None]>=thresholds[None,:],1.,-1.)
        for gain, sign in cases:
            # Calculate differences in the current integer's chart. No
            # nearest-integer feedback is applied to the simulated dynamics.
            reports = np.empty(nsteps)
            e = .019*sign
            for j,bit in enumerate(stream):
                rho = RHO*exp(-TAU*j)
                polarity = sign if gain!=0 else sign*(-1.)**j
                perturb = .016*polarity
                after = .02*polarity
                delta = bit*((1+gain)*mass(rho,W)-1)+perturb
                assert abs(delta)<=.10
                e = reset(e+delta,mass(rho,C))+after
                assert abs(e)<CLOSED_BOUND
                reports[j] = counts[j]+e
            assert np.all(np.rint(reports-.1)==counts)
            assert np.all(np.rint(reports+.1)==counts)
            max_error = max(max_error, np.max(abs(reports-counts)))
            assert np.all(np.where(reports[:,None]>thresholds[None,:]-.5,1.,-1.)==targets)
            # H6: endpoint bound, allowing a further 0.018 write deviation
            # and starting anywhere in [-1.6, 1.6]. Use 1/128, since the
            # actual excess in each pulse can only improve contraction.
            err = 2.6/128+.018
            assert err<.04 and 1+err<1.5 and 1-err-.4>0
            max_display = max(max_display,err)
    # Same number of flips and same last phase do not determine the past.
    def flips(word):
        return sum(l!=r for l,r in zip(word[:-1],word[1:]))
    assert flips('+--++')==flips('++-++')==2
    print("H9: %d histories x %d updates; worst counter error %.6g; "
          "threshold error bound %.6g"%(2*len(cases),nsteps,max_error,max_display))


if __name__=='__main__':
    h2()
    h7()
    h6_h8()
    h9()
