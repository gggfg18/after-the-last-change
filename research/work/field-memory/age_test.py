"""K2/K5 checks on S^3. No sampled inequality is used as a proof."""
import numpy as np
from scipy.special import roots_legendre, expit
pi = np.pi

def rule(n,a,b):
    x,w = roots_legendre(n)
    return a+(x+1)*(b-a)/2, w*(b-a)/2

def noise(u,hole,n):
    # Y_m=sin(m x)/(sqrt(V) sin x). Integrate only the changed part.
    m=np.arange(1,n+1)
    def expand(x,w):
        return np.sin(np.outer(m,x))@(w*np.sin(x))
    if hole:
        a,b=9*u/8,5*u/4
        v=.5*a*(np.sinc((m-1)*a/pi)-np.sinc((m+1)*a/pi))
        x,w=rule(512,a,b)
        z=(x-a)/(b-a)
        v+=expand(x,w*expit(1/z-1/(1-z)))
        # Change pole to the antipode, then subtract from the constant function.
        v=np.where(m%2==1,-v,v)
        v[0]+=pi/2
    else:
        x,w=rule(512,0,u/2)
        v=expand(x,w*np.exp(-1/(1-(2*x/u)**2)))
    b=(v[1:]/v[0])**2
    om=np.sqrt(m[1:]**2-1)
    return (b/om).sum()/2,(b*om).sum()/2

def chi(p):
    b=1-((p-2)/.75)**2
    return np.exp(-1/np.maximum(b,1e-9))

def main():
    p,w=rule(512,1.25,2.75)
    w=w*chi(p)/(w@chi(p)**2)
    print("u, u^2 Var(B_small), Var(N_cut)/u^2, Var(B_cut)")
    cases=[(pi,False,0.,0.)]
    for u in (.06,.12,.24,.48,.96,1.54):
        n=int(470/u)
        a,b=noise(u,False,n)
        c,d=noise(u,True,n)
        np.testing.assert_allclose(noise(u,False,2*n),(a,b),rtol=2e-7)
        np.testing.assert_allclose(noise(u,True,2*n),(c,d),rtol=2e-6)
        assert .1<u*u*a<100 and .01<d/u**2<10
        print('%.3f %.7f %.7f %.7f'%(u,u*u*a,d/u**2,c))
        cases.extend([(u,True,a,b),(pi-u,False,c,d)])
    ratio=[]
    for s,small,B,N in cases:
        for t in (1.,3.,30.,300.,3000.,30000.):
            D=1/s+t*(pi-s)
            sig2=B if small else B+t*t*N
            v=t if small else 0.
            for h in (.1,1.,D/10,D,10*D,t):
                k=.12/(D+h)
                # Half the sine contrast for one local effect, in a stable form.
                x=k*(p-k/2)
                contrast=np.exp(-.5*k*k*sig2)*(w@(chi(p-k)*np.cos((v+h/2)*x)*np.sin(h*x/2)))
                ratio.append(contrast/min(1.,h/D))
    assert min(ratio)>.01 and max(ratio)<1
    print('%d single-effect contrasts / scale in [%.6f,%.6f]'%(len(ratio),min(ratio),max(ratio)))
    print("Test packet p in (1.25,2.75), no fit to optimal probabilities.")
if __name__=='__main__':
    main()
