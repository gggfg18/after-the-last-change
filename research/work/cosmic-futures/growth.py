"""Separate, illustrative growth-only check. No product with DESI likelihood."""
from data_fit import base,sha1,rad,E2,np,json,solve_ivp,log,sqrt,exp
for path,sha in [('sdss_DR12Consensus_final.dat','bb63a32f98d09179293f8c3a75282e5c5b77797e'),
                 ('final_consensus_covtot_dM_Hz_fsig.txt','616cdca42c69058521dae44f458d49509534d69c')]:
    b=(base/path).read_bytes().replace(b'\r\n',b'\n')
    assert sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()==sha
m=json.loads((base/'fits.json').read_text('utf8'))['baseline']['m']
C=np.loadtxt(base/'final_consensus_covtot_dM_Hz_fsig.txt')[2::3,2::3]
z,dat=np.loadtxt(base/'sdss_DR12Consensus_final.dat',usecols=[0,1])[2::3].T
P=np.linalg.inv(C)
def grow(s,start=.05):
    # Fraction s of original dust replaced by smooth canonical scalar.
    f0=(sqrt(25-24*s)-1)/4
    def rhs(n,Y):
        D,p=Y
        a=exp(n); B=E2(a,m,0)
        drag=2-(3*m/a**3+4*rad/a**4)/(2*B)
        return [p,-drag*p+1.5*m*(1-s)*D/(a**3*B)]
    def riccati(n,Y):
        rate,lnD=Y
        return [rhs(n,[1.,rate])[1]-rate**2,rate]
    sol=solve_ivp(rhs,[log(start),0],[1.,f0],rtol=1e-12,atol=1e-13,dense_output=True,method='DOP853')
    alt=solve_ivp(riccati,[log(start),0],[f0,0.],rtol=1e-12,atol=1e-13,dense_output=True)
    rates,ld=alt.sol(-np.log1p(z))
    F=sol.sol(-np.log1p(z))[1]/sol.y[0,-1]
    assert np.max(abs(F-rates*np.exp(ld-alt.y[1,-1])))<1e-10
    amp=F@P@dat/(F@P@F)
    delta=dat-amp*F
    return dict(s=s,start=start,D=sol.y[0,-1],F=F.tolist(),amp=amp,
                preds=(amp*F).tolist(),chi2=delta@P@delta,today_rate=sol.y[1,-1]/sol.y[0,-1])
if __name__=='__main__':
    arr=[grow(s,a) for a in [.05,.1,.025] for s in [0,.05,.1,.2]]
    for i in range(4):print(arr[i])
    print('max sensitivity',max(abs(r['amp']-arr[j%4]['amp']) for j,r in enumerate(arr)))
    out=dict(z=z.tolist(),observed=dat.tolist(),error=np.sqrt(C.diagonal()).tolist(),rows=arr)
    (base/'growth.json').write_text(json.dumps(out,indent=2),'utf8')
