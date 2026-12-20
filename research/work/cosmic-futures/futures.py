"""Checks of the three extensions and the information loss near the hilltop."""
from data_fit import *
from scipy.special import expit,ndtri
from scipy.optimize import brentq
def trajectory(m,Vf,db=.04,q=.1):
    def ref(b):return sqrt(E2(b,m,q))
    def source(w):
        b=1+db*w
        V=3*(1-m-rad)-.5*q*q-1.25*q*q*(b**4-1)
        S=0 if w<=0 else 1 if w>=1 else expit(1/(1-w)-1/w)
        dS=0 if w<=0 or w>=1 else S*(1-S)*(1/(1-w)**2+1/w**2)
        assert V>Vf and 0<=S<=1
        return q*b/ref(b)*db,(1-S)*V+S*Vf,-(1-S)*5*q*q*b**3*db+(Vf-V)*dS
    d=quad(lambda w:source(w)[0],0,1)[0]
    assert d<q*(1-exp(-.25))/3
    def dy(w,u):
        t,y,H,v=u; df,V,Vw=source(w)
        k=df/v
        return [k,H*k,-.5*(v*v+3*m*exp(-3*y)+4*rad*exp(-4*y))*k,-3*H*df-Vw/v]
    res=solve_ivp(dy,(0,1),[0.,0.,1.,q],rtol=2e-13,atol=5e-15,method='DOP853',max_step=.01)
    assert res.success
    t,y,H,v=res.y; V=np.array([source(x)[1] for x in res.t])
    residual=max(abs(H**2-(v*v/2+V)/3-m*np.exp(-3*y)-rad*np.exp(-4*y)))
    assert residual<1.e-10
    t,y,H,v=res.y[:,-1]
    a=exp(y); P=v*a**3
    def D(b):return P**2/6+rad*b*b+m*b**3+Vf*b**6/3
    def rhs(t,u):
        y,H=u
        return [H,-.5*(P**2*exp(-6*y)+3*m*exp(-3*y)+4*rad*exp(-4*y))]
    def close(t,u):return u[0]-log(.01)
    close.terminal=True;close.direction=-1
    def turn(t,u):return u[1]
    track=solve_ivp(rhs,(t,4.),[y,H],events=[turn,close],dense_output=True,
           rtol=1e-12,atol=1e-14,method='DOP853',max_step=.025)
    assert track.success
    dst=dict(V=Vf,width=d,exit=t,a=a,H=H,P=P,residual=residual)
    late=np.linspace(t,track.t[-1],240)

    arr=np.column_stack([np.r_[res.y[0,:],late[1:]],
            np.exp(np.r_[res.y[1,:],track.sol(late)[0,1:]])])
    if Vf<0:
        A=brentq(D,a,5,xtol=1e-14)
        # D(b)=(A-b)*R(b) removes cancellation at turnaround.
        def R(b):return -rad*(A+b)-m*(A*A+A*b+b*b)-Vf/3*sum(A**(5-j)*b**j for j in range(6))
        def to_max(b):
            return quad(lambda u:2*(A-u*u)**2/sqrt(R(A-u*u)),0,sqrt(A-b),epsabs=4e-13)[0]
        tstar=t+to_max(a)
        tc=tstar+to_max(0.)
        err=max(abs(tc-(track.t_events[1][0]+quad(lambda b:b*b/sqrt(D(b)),0,.01)[0])),
                abs(tstar-track.t_events[0][0]))
        assert err<4e-9
        dst.update(amax=A,turn=tstar,crunch=tc,cross_err=err)
        arr=np.vstack([arr,[tc,0.]])
    else:
        assert not len(track.t_events[0])

    dst['plot']=arr.round(8).tolist()
    return dst

def leading(m,g):
    L=1-m-rad
    def f(n,y):
        a=exp(n);u,U,z,Z,B=y
        h2=E2(a,m,0); k=3-(3*m/a**3+4*rad/a**4)/(2*h2)
        return [U,6*L/h2*u-k*U,Z,(6*L*z+4.5*L*u*u)/h2-k*Z,-2*h2*U*Z]
    sol=solve_ivp(f,(-log(1e4),0),[1,0,0,0,-L*.5],method='DOP853',
                  dense_output=True,rtol=1e-12,atol=1e-14)
    u,U,z,Z,B=sol.y
    assert max(abs(B+2*L*u*z+.5*L*u**3-E2(np.exp(sol.t),m,0)*U*Z/3))<2e-10
    def baseH(z):return np.sqrt(E2(1/(1+z),m,0))
    def dh(z):return -sol.sol(-np.log1p(z))[-1]/baseH(z)**3
    vec=[]
    for zi,tag in zip(zs,tags):
        M=quad(lambda t:1/baseH(t),0,zi)[0]
        J=quad(dh,0,zi)[0];H=1/baseH(zi)
        if tag.startswith("DM"): val=J
        elif tag.startswith("DH"):val=dh(zi)
        else: val=(zi*M*M*H)**(1/3)*(2*J/M+dh(zi)/H)/3
        vec.append(val*g)
    lam=(sqrt(33)-3)*sqrt(L)/2
    return dict(coeff=vec,K=sqrt(norm2(np.array(vec))),eigen=lam,
                turn_step=log(10)/lam,rate=6*lam)
def fastest(m,S,q=.1):
    # Comparison orbit. Linear potential until H=-100. Bound the omitted duration.
    U0=3*(1-m-rad)-q*q/2
    def rhs(t,u):
        y,H,v,x=u
        return [H,-.5*(v*v+3*m*exp(-3*y)+4*rad*exp(-4*y)),S-3*H*v,v]
    def ev(t,u):return u[1]
    def stop(t,u):return u[1]+100
    stop.terminal=True
    r=solve_ivp(rhs,(0,120),[0,1,q,0],events=(ev,stop),method='DOP853',rtol=1e-12,atol=1e-13)
    y,H,v,x=r.y
    assert max(abs(H**2-(U0-S*x+v*v/2)/3-m*np.exp(-3*y)-rad*np.exp(-4*y))/(1+H**2))<1e-7
    return dict(S=S,turn=r.t_events[0][0],min=(sqrt(q*q+2*U0)-q)/S,bracket=[r.t[-1],r.t[-1]+2/300])
if __name__=='__main__':
    fits=json.loads((base/'fits.json').read_text('utf8'))
    m=fits['roll']['m']
    stats=[trajectory(m,w) for w in [3*(1-m-rad)-.015,0.,-3.]]
    for t in stats:print({k:v for k,v in t.items() if k!='plot'})
    th=leading(fits['baseline']['m'],fits['baseline']['scale'])
    print({k:v for k,v in th.items() if k!='coeff'})
    for pair in fits['pairs'][2:6]:
        k=pair['D']/pair['delta']**3
        print(pair['delta'],k,np.ceil((2*ndtri(.9)/pair['D'])**2))
        assert abs(k/th['K']-1)<.002
    speed=[fastest(m,s) for s in [.6,1.,2.,4.]]
    print(speed)
    a=np.linspace(.2,1.,90)
    past=np.array([[-quad(lambda b:1/(b*sqrt(E2(b,m,q0))),x,1)[0],x] for x in a])
    data=dict(stats=stats,precision=th,speed=speed,past=past.round(8).tolist())
    (base/'results.json').write_text(json.dumps(data,indent=2),'utf8')
