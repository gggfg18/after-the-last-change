"""Offline two-frame trial. Use one fixed published oscillator trace. No fitting on the hold-out.
Rebuild binary observations from the original using 'python timing_data.py --prepare' next to trace.csv.
Otherwise run 'python timing_data.py'. See DATA.md for authorship, license, selection and limitations.
"""
from pathlib import Path
from math import exp, floor
from statistics import median
import json,sys,hashlib,gzip
from bisect import bisect_left
root=Path(__file__).resolve().parent

def prepare():
    raw=(root/"trace.csv").read_bytes()
    if hashlib.sha256(raw).hexdigest()!='15d18dfdf897cc25112403453a9f0891e9edfdfe7b13ce72806dd96cebe6f2c5':
        raise ValueError('Unexpected input waveform')
    time=[];freq=[]
    for line in raw.decode('utf-8-sig').splitlines():
        t,x=map(float,line.strip().replace(',','.').split(';')[:2])
        time.append(t);freq.append(x)
    n=len(time);k=n//4
    threshold=median(freq[:k])
    spacing=(time[-1]-time[0])/(n-1)
    lagerr=max(abs(t-time[0]-i*spacing) for i,t in enumerate(time))
    seq=bytes(int(x>threshold) for x in freq)
    # Additional sensitivity analysis, defined after noticing irregular sampling.
    dt=0.25e-6
    gaps=[b-a for a,b in zip(time,time[1:])]
    assert min(gaps)>0 and max(gaps)<dt
    selected=[]; worst=0
    for i in range(1,1+floor((time[-1]-time[k])/dt)):
        a=time[k]+i*dt
        j=bisect_left(time,a,lo=k)
        j=min([j-1,j],key=lambda h:abs(time[h]-a))
        selected.append(seq[j]);worst=max(worst,abs(time[j]-a))
    gridbits=bytes(selected)
    (root/'uniform.gz').write_bytes(gzip.compress(gridbits,mtime=0))
    info=dict(n=n,k=k,threshold=threshold,step=spacing,grid_max_error=lagerr,t0=time[0],t1=time[-1],
              gap_min=min(gaps),gap_max=max(gaps),uniform_dt=dt,uniform_worst=worst,
              uniform_sha256=hashlib.sha256(gridbits).hexdigest(),
              source_sha256=hashlib.sha256(raw).hexdigest(),bits_sha256=hashlib.sha256(seq).hexdigest())
    print(info)
    (root/'wave.json').write_text(json.dumps(info,indent=2)+'\n',encoding='utf8')
    (root/'bits.gz').write_bytes(gzip.compress(seq,mtime=0))
    return info

def same(bits,lag):
    if not 0<lag<len(bits): raise ValueError('lag')
    return sum(a==b for a,b in zip(bits,bits[lag:]))/(len(bits)-lag)

def stats(bits,ds,dl):
    y=bits[dl:]
    xs=bits[dl-ds:-ds]
    xl=bits[:-dl]
    assert len(y)==len(xs)==len(xl)
    n=len(y)
    p_s=sum(a==b for a,b in zip(xs,y))/n
    p_l=sum(a==b for a,b in zip(xl,y))/n
    full=0.5+(p_s-p_l)/2
    from collections import Counter
    # Both trials have exactly the same Y. The readout is a fixed same/different rule.
    # Average over an independent symmetric write error, not over new physical measurements.
    dists=[Counter(zip(xs,y)),Counter(zip(xl,y))]
    scores=[]
    for q in (.5,.75,.9,1):
        vals=[]
        for m in (0,1):
            for z in (0,1):
                vals.extend([q*dists[m][z,z],(1-q)*dists[m][1-z,z]] if m==0 else [q*dists[m][1-z,z],(1-q)*dists[m][z,z]])
        exact=sum(vals)/(2*n)
        assert abs(exact-(0.5+(2*q-1)*(full-0.5)))<1e-12
        scores.append(exact)
    return dict(pairs_per_lag=n,p_same_short=p_s,p_same_long=p_l,score_q50_q75_q90_q100=scores,p_plus_y=sum(y)/n,
        p_plus_x_short=sum(xs)/n,p_plus_x_long=sum(xl)/n)

def diagnostics(seq):
    mu=2*sum(seq)/len(seq)-1
    c2,c4=((2*same(seq,j)-1-mu*mu)/(1-mu*mu) for j in (2,4))
    return mu,c2,c4,c2*c2,c4-c2*c2

def run():
    info=json.loads((root/'wave.json').read_text(encoding='utf8'))
    bits=gzip.decompress((root/'bits.gz').read_bytes())
    assert hashlib.sha256(bits).hexdigest()==info['bits_sha256']
    n=info['n'];k=info['k']
    assert len(bits)==n and set(bits)=={0,1}
    train=bits[:k]
    grid=[2**j for j in range(30) if 2**j<=k//16]
    cc={d:2*same(train,d)-1 for d in grid}
    ds,dl=min(((i,j) for i in grid for j in grid if i<j),
               key=lambda ij: (cc[ij[0]]-exp(-.2))**2+(cc[ij[1]]-exp(-4))**2)
    test=bits[k:]
    report=stats(test,ds,dl)
    blocks=[stats(test[len(test)*i//8:len(test)*(i+1)//8],ds,dl) for i in range(8)]
    print('Calibration autocorrelations:',cc)
    print('Selected lags in samples',ds,dl)
    print('Calibration fraction +',sum(train)/k)
    print('Test',report)
    print('Non-overlapping blocks, within-block pairs only (descriptive, not confidence bounds):')
    print('q = 1', [round(x['score_q50_q75_q90_q100'][-1],6) for x in blocks])
    print('q = .9',[round(x['score_q50_q75_q90_q100'][-2],6) for x in blocks])
    print('Y only = 0.5 by construction.')
    uniform=gzip.decompress((root/'uniform.gz').read_bytes())
    assert hashlib.sha256(uniform).hexdigest()==info['uniform_sha256']
    print('Sensitivity analysis on the test portion, nearest grid point, 0.5 and 100 microseconds')
    print(stats(uniform,2,400))
    print('Uniform blocks', [round(stats(uniform[len(uniform)*i//8:len(uniform)*(i+1)//8],2,400)['score_q50_q75_q90_q100'][-1],6) for i in range(8)])
    # Same stationary symmetric Markov process would predict corr(2d)=corr(d)^2.
    print('Calibration C(2), C(4), C(2)^2',cc[2],cc[4],cc[2]**2)
    print('Test C(2), C(4), C(2)^2',2*same(test,2)-1,2*same(test,4)-1,(2*same(test,2)-1)**2)
    print('Time-grid centered check: mu,C(2),C(4),C(2)^2, excess', diagnostics(uniform))
    print('Time-grid block excesses', [round(diagnostics(uniform[len(uniform)*i//8:len(uniform)*(i+1)//8])[-1],6) for i in range(8)])
    return cc,ds,dl,report,blocks

if __name__=='__main__':
    if '--prepare' in sys.argv: prepare()
    run()
