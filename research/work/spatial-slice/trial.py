import numpy as np, math
from scipy.optimize import minimize
from scipy.special import roots_legendre
for n in (4,8,12):
 r,w=roots_legendre(n+1);r=np.sqrt((1+r[:,None])/2)
 ang=np.arange(4*n+1)*2*np.pi/(4*n+1)
 x,y=[(r*b(ang)).ravel() for b in (np.cos,np.sin)]
 w=np.repeat(w/2,len(ang))/len(ang)
 mons=[(i,d-i) for d in range(2,n+1,2) for i in range(d+1)]
 p=[np.stack([math.factorial(i)//math.factorial(i-a)*math.factorial(j)//math.factorial(j-b)*x**(i-a)*y**(j-b) if i>=a and j>=b else x*0 for i,j in mons],axis=1) for a,b in ((1,0),(0,1),(2,0),(0,2),(1,1))]
 X,Y=x[:,None],y[:,None]
 g=X*p[0]+Y*p[1]
 h=(1-X**2)*p[2]+(1-Y**2)*p[3]-2*X*Y*p[4]
 A=np.stack([*p,g,h],axis=1)
 L=np.linalg.cholesky(np.einsum('jki,jkl,j->il',A,A,w))
 inv=np.linalg.inv(L.T)
 a,b,c,d,e,u,t=[v@inv for v in [*p,g,h]]
 W=(1-X**2-Y**2)
 def fn(z):
  av,bv,cv,dv,ev,uv,tv=[(v@z)[:,None] for v in [a,b,c,d,e,u,t]]
  dvv=2*(av*a+bv*b-uv*u)
  dee=(W*(dv*c+cv*d-2*ev*e)-2*(uv*t+tv*u)+6*uv*u)/2
  v=(dvv@z)/2; ee=(dee@z)/2
  den=v*v@w
  val=(0.05*ee*ee-0.6*v*ee+0.175*v*v)@w / den
  grad=(((0.1*ee-0.6*v)*w)@dee+(((0.35-2*val)*v-0.6*ee)*w)@dvv)/den
  return val,grad
 best=100
 for i in range(24):
  s=minimize(fn,np.random.default_rng(i).normal(size=len(mons)),jac=True,method="L-BFGS-B",options={"maxiter":800})
  if s.fun<best:
   best=s.fun
   print(n,i,s.fun,s.nit,flush=True)
   if best<-1.e-7:
    print(mons,repr((inv@s.x).tolist()));raise SystemExit