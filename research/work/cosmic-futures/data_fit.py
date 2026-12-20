"""DESI DR2 BAO-only checks. Lengths in rd; the ruler is a nuisance parameter."""
from pathlib import Path
from hashlib import sha1
import csv, json
import numpy as np
from scipy.linalg import cholesky,solve_triangular
from scipy.integrate import quad,solve_ivp
from scipy.optimize import minimize_scalar
from scipy.special import roots_legendre
from scipy.stats import chi2
from math import exp,log,sqrt,tanh,pi,erf
base=Path(__file__).resolve().parent
for key,digest in [('mean','8aff444fdb42c0946342aa0011ab287eda097c4c'),
                   ('cov','fd8e5697ab61379b07b52efb781ea6713417a4d9')]:
    f=base/f'desi_{key}.txt'
    raw=f.read_bytes().replace(b'\r\n',b'\n')
    assert sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==digest
zs,obs=np.loadtxt(base/'desi_mean.txt',usecols=[0,1],unpack=True)
tags=np.loadtxt(base/'desi_mean.txt',dtype=str,usecols=2)
C=np.loadtxt(base/'desi_cov.txt')
assert C.shape==(13,13) and np.max(abs(C-C.T))<1e-8
R=cholesky((C+C.T)/2,lower=True)
def wh(x):return solve_triangular(R,x,lower=True)
def norm2(x):return float(np.sum(wh(x)**2))
rad=9e-5
q0=.1
def E2(a,m,q):return m/a**3+rad/a**4+1-m-rad+q*q*(1-a**4)/4
X,W=roots_legendre(80)
def geom(invE,independent=False):
    if independent:
        dm=np.array([quad(invE,0,z,epsabs=2e-13,epsrel=2e-13)[0] for z in zs])
    else:
        dm=zs/2*np.sum(W*invE(zs[:,None]*(X+1)/2),axis=1)
    dh=invE(zs)
    return np.where(tags=='DM_over_rs',dm,np.where(tags=='DH_over_rs',dh,(zs*dm**2*dh)**(1/3)))
def fixed(m,q,independent=False):
    f=geom(lambda z:1/np.sqrt(E2(1/(1+z),m,q)),independent)
    scale=float(wh(f)@wh(obs)/(wh(f)@wh(f)))
    return norm2(scale*f-obs),scale,f*scale
def fit(q):
    sol=minimize_scalar(lambda m:fixed(m,q)[0],bounds=(.1,.5),method='bounded',options={'xatol':1e-12})
    assert sol.success
    m=sol.x; val,g,pred=fixed(m,q)
    check=fixed(m,q,True)
    assert max(abs(check[2]-pred))<1e-9
    return dict(m=m,q=q,scale=g,hrd=2997.92458/g,chi2=val,dof=11,
        p=chi2.sf(val,11),w0=-1+q*q/(3*(1-m-rad)),pred=pred.tolist())
def hill(m,d,ell=1.,prec=1e-11):
    # Same analytic potential. Reference units taken from the d=0 fit.
    V0=3*(1-m-rad)
    def pot(x):
        y=np.tanh(x/ell)
        return V0*(1-y*y-.5*y**3),-V0/ell*y*(2+1.5*y)*(1-y*y)
    def E(y,x,v):return np.sqrt(m*np.exp(-3*y)+rad*np.exp(-4*y)+(v*v/2+pot(x)[0])/3)
    def dy(y,u):
        x,v=u; h=E(y,x,v)
        return [v/h,-3*v-pot(x)[1]/h]
    sol=solve_ivp(dy,(-log(1e4),0),[d,0.],dense_output=True,rtol=prec,atol=prec*1e-4,method='DOP853')
    assert sol.success
    def invE(z):
        y=-np.log1p(z)
        x,v=sol.sol(np.ravel(y))
        return np.reshape(1/E(np.ravel(y),x,v),np.shape(y))
    x,v=sol.y[:,-1]; h=E(0,x,v)
    out=dict(initial=d,today=[x,v,h],w0=-1+v*v/(.5*v*v+pot(x)[0]))
    if d<=0:return out,geom(invE)
    # Keep H as a variable through turnaround. Terminate well before the singularity.
    def event(t,u):return u[3]
    def stop(t,u):return u[3]+100
    stop.terminal=True
    def evolve(t,u):
        y,x,v,h=u
        return [h,v,-3*h*v-pot(x)[1],-(v*v+3*m*exp(-3*y)+4*rad*exp(-4*y))/2]
    fut=solve_ivp(evolve,(0,500),[0,x,v,h],events=[event,stop],rtol=prec,atol=prec*1e-3,
                  method='DOP853',max_step=.15)
    assert fut.status==1 and len(fut.t_events[0])==1
    y,x,v,h=fut.y
    res=h**2-m*np.exp(-3*y)-rad*np.exp(-4*y)-(v**2/2+pot(x)[0])/3
    out.update(turn=fut.t_events[0][0],amax=exp(fut.y_events[0][0][0]),crunch_bracket=[fut.t[-1],fut.t[-1]+2/300],
               residual=float(np.max(abs(res)/(1+h*h))))
    assert out['residual']<2e-7
    return out,geom(invE)
def analyse():
    ref,roll=fit(0),fit(q0)
    m,g=ref['m'],ref['scale']
    test=[]
    for d in [.1,.03,.01,.003,.001,.0001,1e-5,1e-6,1e-8]:
        L,f=hill(m,-d)
        A,z=hill(m,d)
        K,z1=hill(m,d,prec=1e-12)
        assert abs(A['turn']-K['turn'])<1e-5 and max(abs(z1-z))<1e-8
        distance=np.sqrt(norm2((z-f)*g))
        L['chi2']=norm2(f*g-obs);A['chi2']=norm2(z*g-obs)
        test.append(dict(delta=d,minus=L,plus=A,D=distance if d>=1e-4 else None,success=.5+.5*erf(distance/np.sqrt(8)) if d>=1e-4 else None,
                       cross=abs(K['turn']-A['turn'])))
    y=np.array(roll['pred'])
    with open(base/'predictions.csv','w',encoding='utf8',newline='') as fp:
        w=csv.writer(fp);w.writerow(['z','observable','data','sigma','LCDM','positive','zero','negative','roll_pull_marginal'])
        for i,r in enumerate(y):w.writerow([zs[i],tags[i],obs[i],np.sqrt(C[i,i]),ref['pred'][i],r,r,r,(r-obs[i])/np.sqrt(C[i,i])])
    out=dict(baseline=ref,roll=roll,pairs=test)
    (base/'fits.json').write_text(json.dumps(out,indent=2),'utf8')
    return out
if __name__=='__main__':
    s=analyse()
    for j in ['baseline','roll']:print({k:v for k,v in s[j].items() if k!='pred'})
    for t in s['pairs']:print('%.2g'%t['delta'],*(f'{v:.10g}' for v in [t['D'] or np.nan,t['success'] or np.nan,t['minus']['chi2'],t['plus']['chi2'],t['plus']['turn'],*t['plus']['crunch_bracket'],t['cross']]))
