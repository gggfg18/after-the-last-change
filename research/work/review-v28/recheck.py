"""From the project root run python -B work/review-v28/recheck.py.
Independent audit tests. Decimal samples and finite differences are not proofs.
"""
from decimal import Decimal as D, getcontext
from pathlib import Path
import json, os
os.chdir(Path(__file__).resolve().parents[2])
def reg(v):
    return json.loads(Path(f"outputs/Proof-Register-v{v}.json").read_text(encoding='utf8'))
old=reg(19)
for v in range(20,29):
    rows=reg(v)
    k=len(rows)-len(old)
    assert len({r["id"] for r in rows})==len(rows)
    assert rows[k:]==old
    print("Version",v,"added",k,"retained",len(old))
    old=rows
assert len(rows)==1843 and len(rows)-len(reg(19))==667
assert len(rows)-len(reg(27))==76
assert all(r["id"]==f"QM{i:02}" for i,r in enumerate(rows[:76],1))
print("Registry continuity passed. No originality inference.")
getcontext().prec=132
pi=D("3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628")
A=1/(1440*pi**2)
C=1/(4*pi**2)
D0=D("1.5")-3*A-C
exp=D.exp
def X(u,h):
    return h*h+exp(-2*u)
def F(u,h,Q):
    x=X(u,h)
    return (1-Q/2-x)/(1-2*A*x)-h*h
def thermo(u,h,Q,z):
    x=X(u,h)
    rho=3*x-D('1.5')-3*A*x*x-C*exp(-4*u)
    entropy=((rho+3*Q/4)*exp(4*u)/D0).ln()-z*z
    w=4*rho/3+Q
    assert w>1
    assert abs(D0*exp(-4*u+entropy+z*z)-3*Q/4-rho)<D('1e-119')
    return entropy
def ref(t):
    if t>=0:
        return D(0),D(0),D(0),D(0)
    l=-1/t
    e=exp(-l*l)
    u=-e
    h=2*l**3*e
    dh=(6*l**4-4*l**6)*e
    x=X(u,h)
    y=dh+h*h
    q=2*(1-x-y)+4*A*x*y
    assert abs(F(u,h,q)-dh)<D("1e-119")
    return u,h,q,exp(-l)
t0=-1/D(11)
u0,h0,q0,z0=ref(t0)
s0=thermo(u0,h0,q0,z0)
for l in map(D,[11,12,13,15]):
    u,h,q,z=ref(-1/l)
    x=X(u,h)
    d=D('1e-40')
    numeric=(F(u+d,h,q)-F(u-d,h,q))/(2*d)
    algebra=2*exp(-2*u)*(1-2*A*(1-q/2))/(1-2*A*x)**2
    assert algebra>0 and abs(numeric-algebra)<D('1e-70')
    y=F(u,h,q)+h*h
    assert abs(x+(1-2*A*x)*y-1+(q-4*A*x*y)/2+2*A*x*y)<D("1e-119")
    assert y<0
def trial(power,steps):
    eps=D(10)**(-power)
    assert h0>eps
    s=thermo(u0,h0-eps,q0,z0)
    # Evolve deviations from the exact reference to suppress truncation noise.
    def rhs(t,b):
        u,h,q,z=ref(t)
        v,g=b
        return g,F(u+v,h+g,q)-F(u,h,q)
    def move(b,x,k):
        return tuple(y+k*w for y,w in zip(b,x))
    b=(D(0),-eps)
    dt=-t0/steps
    for i in range(steps):
        t=t0+dt*i
        d1=rhs(t,b)
        d2=rhs(t+dt/2,move(b,d1,dt/2))
        d3=rhs(t+dt/2,move(b,d2,dt/2))
        d4=rhs(t+dt,move(b,d3,dt))
        b=move(b,[x+2*y+2*z+w for x,y,z,w in zip(d1,d2,d3,d4)],dt/6)
        assert b[0]<0 and b[1]<0
    u,h=b
    S=thermo(u,h,D(0),D(0))
    K=D0*exp(S)+C
    acrit=(4*A*K/(3*(1-2*A))).sqrt().sqrt()
    assert 0<acrit<exp(u)<1 and h<0
    print("eps",eps,"steps",steps,"delta entropy",format(s-s0,'.3E'),"u(0)/eps",format(u/eps,'.12f'),"H(0)/eps",format(h/eps,'.12f'),"critical a",format(acrit,'.10f'))
    assert abs(X(u,h)-A*X(u,h)**2-D('.5')-K*exp(-4*u)/3)<D("1e-119")
    return u/eps,h/eps
for power in (52,60):
    b1=trial(power,40)
    b2=trial(power,80)
    assert max(abs(x-y) for x,y in zip(b1,b2))<D('2e-13')
print("All checks passed. Conditional model only.")
