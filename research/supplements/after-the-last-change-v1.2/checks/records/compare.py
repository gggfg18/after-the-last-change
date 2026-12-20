"""Retrospective diagnostic on five processed traces. Not an independent validation.
Fit A0 only across a fixed lag grid. Evaluate the unweighted RMS autocorrelation
error across the same lags in A1...A4, without refitting either candidate.
"""
from pathlib import Path
from math import exp,sqrt,fsum
import gzip
import hashlib
import json

ROOT=Path(__file__).resolve().parent
LAGS=(1,2,4,8,16,32,64,128,256,400,512,1024)
def series():
    meta=json.loads((ROOT/'wave.json').read_text('utf8'))
    ds=json.loads((ROOT/'replicas'/'replicas.json').read_text('utf8'))['traces']
    for i in range(5):
        tag='A'+str(i)
        fn=ROOT/'uniform.gz' if i==0 else ROOT/'replicas'/(tag+'.gz')
        sha=meta['uniform_sha256'] if i==0 else ds[tag]['grid_sha256']
        x=gzip.decompress(fn.read_bytes())
        if hashlib.sha256(x).hexdigest()!=sha:raise ValueError(tag)
        mu=2*sum(x)/len(x)-1
        data=[]
        for d in LAGS:
            pairs=sum(a==b for a,b in zip(x,x[d:]))
            data.append((2*pairs/(len(x)-d)-1-mu*mu)/(1-mu*mu))
        yield tag,data

def rms(actual,pred):
    return sqrt(fsum((a-b)**2 for a,b in zip(actual,pred))/len(actual))

def fit(data,allow_noise):
    def candidate(k):
        # k is the decay per step, in inverse units of 0.25 microseconds.
        shape=[exp(-k*d) for d in LAGS]
        a=1.0
        if allow_noise:
            a=min(1,max(0,fsum(x*y for x,y in zip(shape,data))/fsum(x*x for x in shape)))
        pred=[a*v for v in shape]
        return rms(data,pred),k,a,pred
    # Include k=0, and use a log grid to avoid missing slow modes.
    grid=[0]+[10**(-7+i*.005) for i in range(1701)]
    j=min(range(len(grid)),key=lambda i:candidate(grid[i])[0])
    low,high=grid[max(0,j-1)],grid[min(len(grid)-1,j+1)]
    for _ in range(70):
        a,b=(2*low+high)/3,(low+2*high)/3
        if candidate(a)[0]<candidate(b)[0]:high=b
        else:low=a
    return min(candidate((low+high)/2),candidate(grid[j]))

def run():
    records=list(series())
    bare,extra=[fit(records[0][1],flag) for flag in [False,True]]
    print("A0 fit only; actual decay rate and readout error are not identified.")
    print("lags =", LAGS)
    for c in (bare,extra):
        print("k=%.9g A=%.9g RMSE=%.9g"% (c[1],c[2],c[0]))
    results=[]
    for tag,data in records:
        err=[rms(data,c[3]) for c in (bare,extra)]
        results.append(err)
        print("%s: unit amplitude %.7f; free amplitude %.7f"%(tag,*err))
    print("A1-A4 mean RMSE",*[fsum(r[j] for r in results[1:])/4 for j in [0,1]])
    return results
if __name__=='__main__':run()
