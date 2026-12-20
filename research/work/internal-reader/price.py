"""Independent finite checks for H2–H8. Use cycles and explicit weights."""
import numpy as np
from scipy.integrate import quad
from itertools import product
from math import exp,pi,log,atan,fsum
for n in [1,2,3,6,13,48,111]:
    x=np.linspace(0,2*pi,7009)
    L=np.arange(1,n+1)
    coeff=[]
    for k in range(1,n+1):
        f=lambda r:2*(r**(k-1)+(r**(2*n-1-k) if k<n else 0))/(1+r**n)**2
        coeff.append(quad(f,0,1,epsabs=1e-11)[0])
    assert sum(coeff)<=2*sum(1/j for j in range(1,2*n))+1e-9
    p=np.array(coeff)@np.sin(L[:,None]*x)
    assert np.min(p+x-pi*(1-np.cos(n*x))/2)>-1e-10
    for y in [pi/n,3*pi/(2*n),.1,4.32]:
        # Integral version, evaluated without dividing two small numbers.
        q=2*np.sin(y)*quad(lambda r:abs(sum((r*np.exp(1j*y))**j for j in range(n)))**2/(1+r**n)**2,0,1)[0]
        assert abs(q-np.dot(coeff,np.sin(L*y)))<1e-9
    for a in [.03,2.,15.]:
        r=exp(-a/n)
        prob=(1-r**L)*.5
        assert np.min(prob.cumsum()-L*(L+1)*prob[-1]/(2*n))>-1e-12
        assert np.dot(prob,1/L**2)+1e-12>=sum(1/L)*prob[-1]/n
        # Folding the half-Cauchy to [0,pi] gives this density in phase units.
        # Evaluate as an analytic cosine moment and by quadrature.
        w=lambda z:(1-r*r)/pi/((1-r)**2+4*r*np.sin(z/2)**2)
        for k in (0,1,n//2,n):
            moment=quad(lambda u:w(u)*np.cos(k*u),0,pi,limit=260,epsabs=1e-10)[0]
            assert abs(moment-r**k)<2e-9
        energy=quad(lambda u:u*w(u),0,pi,limit=180)[0]*n/2
        assert 2*n/pi*np.dot(prob,1/L**2)<=energy+1e-9
        cap=pi*n
        assert energy<=a/(2*pi)*log(1+(cap/a)**2)+cap/pi*atan(a/cap)+1e-9
print("H2–H7: partial sums, folded cosine law, polynomial lower envelope and coefficients passed.")
def circuits(flow):
    left=dict(flow)
    while max(left.values())>2e-14:
        word=max(left,key=left.get)
        node=word[:-1];seen={};path=[]
        while node not in seen:
            seen[node]=len(path)
            e=max([node+(a,) for a in (0,1)],key=left.get)
            assert left[e]>1e-16
            path.append(e)
            node=e[1:]
        cycle=path[seen[node]:]
        cost=min(left[e] for e in cycle)
        for e in cycle:left[e]-=cost
        yield cycle,cost
for n in range(1,10):
    r=exp(-1.75/n)
    source={}
    for w in product((0,1),repeat=n+1):
        prob=.5
        for a,b in zip(w,w[1:]):prob*=(1+r*(1 if a==b else -1))/2
        source[w]=prob
    got=dict.fromkeys(source,0.)
    energy=0.;ncyc=0
    for ring,z in circuits(source):
        ncyc+=1;L=len(ring)
        labels=[e[0] for e in ring]
        for j,e in enumerate(ring):
            word=tuple(labels[(j+k)%L] for k in range(n+1))
            assert word==e
            got[word]+=z
        V=np.fft.fft(np.array(labels)*2-1)/L
        spec=abs(V)**2
        E=.5*np.dot(2*pi*np.arange(L)/L,spec)
        assert E<=pi/2+1e-10
        energy+=L*z*E
        assert np.max(abs(np.fft.fft(spec).imag))<1e-9
    assert max(abs(got[k]-source[k]) for k in got)<1e-10
    assert pi*(1-r**n)/4<=energy+1e-10<=pi/2+1e-9
    print('H8 n, cycles, dimensionless post-energy',n,ncyc,energy)
print('H8 all distributions, orthogonal cycle construction and energies passed.')
