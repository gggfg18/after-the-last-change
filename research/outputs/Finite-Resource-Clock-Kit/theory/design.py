"""Finite catalog inverse-design solver. Exhaustive deterministic decoders + KL projection.
The numerical search never treats a rounded result as an interval proof.
"""
import math as m
import itertools,json,argparse
from pathlib import Path

def need(b,s):
    if not b:raise ValueError(s)

def prob(x):
    return all(m.isfinite(a) and 0<=a<=1 for a in x) and abs(m.fsum(x)-1)<1e-12

def mul(A,B):
    cols=list(zip(*B))
    return [[m.fsum(x*y for x,y in zip(row,col)) for col in cols] for row in A]

def validate(pi,L):
    n=len(pi)
    need(n and prob(pi) and min(pi)>0,'need strictly positive normalized equilibrium')
    need(len(L)==n and all(len(row)==n for row in L),'generator dimension')
    for i,row in enumerate(L):
        need(all(m.isfinite(x) and (x>=0 if i!=j else x<=0) for j,x in enumerate(row)),
             'bad rate')
        need(abs(m.fsum(row))<1e-12*max(1.,abs(row[i])),'bad row sum')
        for j,x in enumerate(row):
            need(m.isclose(x*pi[i],L[j][i]*pi[j],rel_tol=1e-11,abs_tol=0),'not reversible')

def path(rates):
    a,b,c,d=rates
    need(min(rates)>0,'positive path rates required')
    w=[b*d,a*d,a*c]
    pi=[x/sum(w) for x in w]
    L=[[-a,a,0],[b,-b-c,c],[0,d,-d]]
    validate(pi,L)
    return pi,L

def transition(L,t):
    """Poisson uniformization on a rescaled interval followed by squaring."""
    need(m.isfinite(t) and t>=0,'bad delay')
    n=len(L)
    I=[[float(i==j) for j in range(n)] for i in range(n)]
    rate=max(-row[i] for i,row in enumerate(L))
    if t*rate==0:return I
    need(t*rate<=1e7,'unsupported time-rate product')
    W=[[v/rate+I[i][j] for j,v in enumerate(row)] for i,row in enumerate(L)]
    k=max(0,m.ceil(m.log2(t*rate)))
    lam=t*rate/(2**k)
    term=m.exp(-lam)
    P=[[v*term for v in r0] for r0 in I]; X=I
    for j in range(1,24):
        term*=lam/j
        X=mul(X,W)
        for i,row in enumerate(P):
            for h in range(n):row[h]+=term*X[i][h]
    for _ in range(k):
        P=mul(P,P)
        P=[[x/m.fsum(row) for x in row] for row in P]
    return P

def KL(mu,pi):
    return m.fsum(x*m.log(x/y) for x,y in zip(mu,pi) if x>0)

def project(pi,h,target):
    """Minimize D(mu||pi) subject to dot(mu,h)>=target."""
    hi=max(h)
    if target>hi:return None
    def score(z):return m.fsum(x*y for x,y in zip(z,h))
    if target<=score(pi):return dict(B=0.,mu=list(pi),score=score(pi))
    extreme=[p if y==hi else 0. for p,y in zip(pi,h)]
    mass=m.fsum(extreme)
    if target==hi:
        return dict(B=-m.log(mass),mu=[x/mass for x in extreme],score=hi)
    def tilt(r):
        w=[x*m.exp(r*(y-hi)) for x,y in zip(pi,h)]
        z=m.fsum(w)
        return [x/z for x in w]
    left=0.;right=1.
    while score(tilt(right))<target:
        right*=2
        if right>1e18:raise ArithmeticError('ill-conditioned near maximum')
    for _ in range(80):
        r=(left+right)/2
        if score(tilt(r))>=target:right=r
        else:left=r
    mu=tilt(right)
    return dict(B=KL(mu,pi),mu=mu,score=score(mu))

def optimize(pi,L,times,prior,target,channel=None):
    validate(pi,L)
    n=len(pi)
    if channel is None:channel=[[float(i==j) for j in range(n)] for i in range(n)]
    need(len(channel)==n and all(len(r)==len(channel[0]) and prob(r) for r in channel),'bad readout')
    k=len(times);o=len(channel[0])
    need(k>=2 and k==len(prior) and prob(prior) and len(set(times))==k and min(times)>0,'invalid task')
    need(0<=target<=1 and k**o<=200000 and n<=80,'target or enumeration outside limits')
    matrices=[mul(transition(L,t),channel) for t in times]
    best=None
    for rule in itertools.product(range(k),repeat=o):
        h=[m.fsum(prior[a]*matrices[a][i][j] for j,a in enumerate(rule)) for i in range(n)]
        # Skip rules that cannot reach target, including constant decisions.
        z=project(pi,h,target)
        if z is not None and (best is None or z['B']<best['B']):
            best=dict(**z,rule_by_symbol=list(rule),scores_by_start_state=h)
    return best

def catalog(doc):
    results=[]
    for item in doc['devices']:
        pi,L=path(item['rates']) if 'rates' in item else (item['pi'],item['L'])
        result=optimize(pi,L,doc['times_s'],doc['prior'],doc['target'],item.get('channel'))
        results.append(dict(name=item['name'],pi=pi,L=L,optimum=result))
    return {'target':doc['target'],'times_s':doc['times_s'],'prior':doc['prior'],
       'all':results,'best_in_catalog':min((r for r in results if r['optimum']),
           key=lambda r:r['optimum']['B'],default=None),
       'note':'Numerical optimum over listed devices, all initial laws and deterministic readouts. No unlisted device is excluded.'}

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('catalog',type=Path,nargs='?',default=Path(__file__).with_name('devices.json'))
    a=p.parse_args()
    try:print(json.dumps(catalog(json.loads(a.catalog.read_text('utf-8'))),indent=2,ensure_ascii=False,allow_nan=False))
    except (KeyError,ValueError,ArithmeticError) as e:p.error(str(e))
