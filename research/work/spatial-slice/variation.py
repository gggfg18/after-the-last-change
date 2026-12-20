import numpy as np, math
from scipy.optimize import minimize
from scipy.special import roots_legendre
for n,lam in [(6,.001),(8,.05),(10,.1)]:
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
 # x is height z.  All Hessians below are tangential to the unit sphere.
 z=x; l=lam
 F=np.cosh(l**.5*z);Y0=np.cosh((2*l)**.5*z)
 dF=l**.5*np.tanh(l**.5*z);dY=(2*l)**.5*np.tanh((2*l)**.5*z)
 N=Y0/F; dN=dY-dF
 rho=3*F*F-6*z*F*F*dF+l*(1-z*z)*(3-F*F)-1.5
 lapN=F*F*((1-z*z)*(l-3*dN*dF)-3*z*dN)
 W=(2/3)*(rho+lapN+1.5)
 s=(W*(dN/(2*z)))/(l*F*F*(5+(1-z*z)*dF/z))
 assert s.min()>.1 and s.max()<.22
 w=w*N*W/F**3
 df=np.concatenate((a[:,None,:],b[:,None,:]),axis=1)
 hh=np.stack((c,e,e,d),axis=1).reshape(len(z),2,2,-1)
 hh[:,0,0]+=2*dY[:,None]*a
 hh[:,0,1]+=dY[:,None]*b;hh[:,1,0]+=dY[:,None]*b
 rxy=np.stack((x,y),axis=1)
 G=np.eye(2)[None,:,:]-rxy[:,:,None]*rxy[:,None,:]
 off=u+dF[:,None]*(G[:,0,0,None]*a+G[:,0,1,None]*b)
 # the two differential-only eigenvalues of G hh give the trace and determinant
 h1=np.einsum('xij,xijm->xm',G,hh)
 sc=(N*F**2)**2/W
 c0=(1-x*x-y*y)[:,None]
 A,B,C=hh[:,0,0],hh[:,0,1],hh[:,1,1]
 quad=np.stack((a,b,A,B,C,off,h1),axis=1)
 def fn(p):
  av,bv,aa,bb,cc,ov,hv=np.transpose((quad@p))[:,:,None]
  dv=2*(N*F)[:,None]**2*(av*a+bv*b-(x[:,None]*av+y[:,None]*bv)*u)
  de=sc[:,None]*(c0*(cc*A+aa*C-2*bb*B)-2*(ov*h1+hv*off)+6*ov*off)
  v=(dv@p)/2; ee=(de@p)/2
  den=v*v@w
  val=((s/2)*(ee-v)**2-.5*ee*v+.125*v*v)@w / den
  grad=(((s*(ee-v)-.5*v)*w)@de+(((.25-2*val)*v-.5*ee-s*(ee-v))*w)@dv)/den
  return val,grad
 best=100
 for i in range(12):
  ystart=np.random.default_rng(i).normal(size=len(mons))
  res=minimize(fn,ystart,jac=True,method="L-BFGS-B",options={"maxiter":450})
  if res.fun<best:
   best=res.fun
   if best<-1.e-7:
    print(mons,repr((inv@res.x).tolist()));raise SystemExit
 print('degree, lambda, min cs2, max cs2, lowest negative-quartic ratio',n,l,s.min(),s.max(),best)