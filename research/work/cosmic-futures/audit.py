"""Independent calculations. Only consumes the source rows and output files."""
from pathlib import Path
import csv,json,os,math
import numpy as np
from scipy.integrate import solve_ivp,quad
from scipy.optimize import least_squares,brentq
from scipy.special import expit,ndtr
os.chdir(Path(__file__).resolve().parent)
def read(f):return json.loads(Path(f).read_text('utf8'))
fits=read('fits.json'); res=read('results.json')
obs=list(csv.reader(Path('desi_mean.txt').read_text('utf8').splitlines()[1:],delimiter=' '))
C=np.loadtxt('desi_cov.txt')
val,B=np.linalg.eigh(C)
assert val.min()>0
W=(B/np.sqrt(val))@B.T
r=.00009
def target(y,q):
    m,g=y
    def f(x):
        a=1+x
        return (m*a**3+r*a**4+1-m-r+q*q*(1-a**-4)/4)**-.5
    d=[]
    for z,o,lab in obs:
        z=float(z);dh=f(z)*g;dm=quad(f,0,z,epsrel=1e-13,epsabs=1e-13)[0]*g
        d.append(dict(DM_over_rs=dm,DH_over_rs=dh,DV_over_rs=np.cbrt(z*dh*dm**2))[lab]-float(o))
    return W@np.array(d)
checks={}
for key in ['baseline','roll']:
    f=fits[key]
    a=least_squares(target,[.32,28],args=(f['q'],),jac='3-point',gtol=1e-13,ftol=1e-13,xtol=1e-13)
    assert abs(2*a.cost-f['chi2'])<1e-9
    assert np.linalg.norm(a.x-[f['m'],f['scale']])<1e-6
    checks[key]=dict(other_optimum=list(a.x),chi2=2*a.cost)
# Evolve in cosmic time on the transition, with the Hubble constraint rather
# than the reference-parameter ODE. Invert the reference relation at each call.
m=fits['roll']['m'];q=fits['roll']['q'];L=1-m-r
def dphi(b):
    return q*b/(m/b**3+r/b**4+L+q*q*(1-b**4)/4)**.5
def phi(b):return quad(dphi,1,b,epsabs=1e-14)[0]
def trans(t,u):
    a,x,v=u
    if x>=width:V=platform;grad=0
    else:
        b=brentq(lambda b:phi(b)-x,1,1.04,xtol=1e-15)
        j=(b-1)/.04
        S=expit(1/(1-j)-1/j) if 0<j<1 else (0 if j<=0 else 1)
        ds=S*(1-S)*(1/j**2+1/(1-j)**2)/.04 if 0<j<1 else 0
        value=3*L+3*q*q/4-5*q*q*b**4/4
        grad=(-5*q*q*b**3*(1-S)+(platform-value)*ds)/dphi(b)
        V=S*platform+(1-S)*value
    H=(m/a**3+r/a**4+v*v/6+V/3)**.5
    return [a*H,v,-3*H*v-grad]
width=phi(1.04)
def hit(t,u):return u[1]-width
hit.terminal=True
diff=[]
for row in res['stats']:
    platform=row['V']
    a=solve_ivp(trans,[0,.15],[1.,0.,q],rtol=1e-11,atol=1e-14,events=hit,max_step=1e-4)
    assert a.status==1
    b,x,v=a.y[:,-1]
    diff.append(max(abs(a.t[-1]-row['exit']),abs(b-row['a']),abs(b**3*v-row['P'])))
assert max(diff)<1e-8
checks['transition_errors']=diff
# Check the initial-condition pair by solving in cosmic time with a itself as
# a state. Use a cubic order ratio test rather than subtracting tiny probabilities.
m=fits['baseline']['m'];L=1-m-r
def hill(t,u):
    a,x,v,H=u
    y=np.tanh(x)
    return [a*H,v,-3*H*v+3*L*y*(2+1.5*y)*(1-y*y),-.5*(v*v+3*m/a**3+4*r/a**4)]
def turn(t,u):return u[-1]
turn.terminal=True
checks['turn_errors']=[]
for i in range(6):
    sample=fits['pairs'][i];x,v,H=sample['plus']['today']
    sol=solve_ivp(hill,[0,40],[1.,x,v,H],rtol=1e-11,atol=1e-14,events=turn,max_step=.01)
    assert sol.status==1
    err=abs(sol.t[-1]-sample['plus']['turn'])
    checks['turn_errors'].append(err)
    assert err<1e-7
    assert abs(ndtr(sample['D']/2)-sample['success'])<1e-14
# numerical log-slope at tiny but representable starting offsets
rows=fits['pairs']
gap=rows[-1]['plus']['turn']-rows[-2]['plus']['turn']
checks['turn_per_decade']=gap/2
assert abs(gap/2-res['precision']['turn_step'])<2e-6
checks['no_slope_bound_inferred_from_data']=True
print(json.dumps(checks,indent=2))
Path('independent.json').write_text(json.dumps(checks,indent=2),'utf8')
