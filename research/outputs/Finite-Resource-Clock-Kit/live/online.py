"""Live host-driven digital endpoint experiment. Only run with your locally built bridge."""
import argparse,csv,ctypes as C,hashlib,json,os,sys,struct,re,time
from datetime import datetime,timezone
from pathlib import Path
root=Path(__file__).resolve().parent
BATCH=64
ROUNDS=32
STEPS=200
NS=10_000_000
def require(ok,msg):
    if not ok:raise RuntimeError(msg)
def sha(x):return hashlib.sha256(x).hexdigest()
def freeze(d):
    d.mkdir(exist_ok=False)
    files=[root/'online.py',root/'bridge.c']+[root.parent/'digital'/f for f in ['clock3.c','clock3.h','thresholds.h']]
    rules=dict(utc=datetime.now(timezone.utc).isoformat(),n=ROUNDS*BATCH,batch=BATCH,
               source='live_cpu_digital',timing='100 Hz host deadlines. Independent fair labels, reset A, latch immediately after tick 10 or 200. No replacement. Count all.',
               criterion='Each tick completed by next deadline and each latch within 10 ms of target. One-sided exact binomial at 0.025 against 0.91. No physical CTMC or power inference.',
               sampling='No early stopping. Inputs precomputed independent OS random words; all consumed words replayable. Only C means long.',
               sources={f.name:sha(f.read_bytes()) for f in files})
    data=(json.dumps(rules,indent=2)+'\n').encode()
    (d/'plan.json').write_bytes(data)
    print('Live SHA256',sha(data))
def read_plan(d,h):
    data=(d/'plan.json').read_bytes()
    require(sha(data)==h,'plan SHA mismatch')
    for name,digest in json.loads(data)['sources'].items():
        file=(root/name if name in ('online.py','bridge.c') else root.parent/'digital'/name)
        require(sha(file.read_bytes())==digest,'program mismatch')
def decide(state):return 'long' if state==2 else 'short'
def wait_until(n):
    while True:
        left=n-time.perf_counter_ns()
        if left<=0:return
        if left>900000:time.sleep((left-700000)*1e-9)
def get_random(d):
    return (d/'input.bin').read_bytes()
def unpack(data,b):
    skip=BATCH+4*BATCH*STEPS
    x=data[b*skip:(b+1)*skip]
    ls=[u&1 for u in x[:BATCH]]
    return ls,struct.unpack('<%dI'%(BATCH*STEPS),x[BATCH:])
def record(d,lib):
    require(not (d/'input.bin').exists(),'refuse to overwrite run')
    api=C.CDLL(str(lib.resolve()))
    byte=C.c_uint8; ptr=C.POINTER(byte)
    reset,tick,latch,read=api.reset_one,api.tick_one,api.freeze_one,api.read_one
    reset.argtypes=latch.argtypes=[ptr]
    tick.argtypes=[ptr,C.c_uint32]
    read.argtypes=[ptr,ptr]
    with (d/'input.bin').open('xb') as stream:stream.write(os.urandom(ROUNDS*BATCH*(1+4*STEPS)))
    data=get_random(d)
    with (d/'ticks.csv').open('x',newline='') as ticks,(d/'observed.csv').open('x',newline='') as obs:
        tx=csv.writer(ticks); ox=csv.writer(obs)
        tx.writerow(['batch','step','start_ns','end_ns'])
        ox.writerow(['trial_id','target','latch_from_ns','latch_to_ns','state','prediction'])
        for b in range(ROUNDS):
            labels,words=unpack(data,b)
            cells=[C.pointer(byte()) for _ in labels]
            out=[byte() for _ in labels]
            for j in cells:require(reset(j),'reset')
            batch=[];observations=[]
            active=list(range(BATCH));start=time.perf_counter_ns()
            for k in range(1,STEPS+1):
                wait_until(start+NS*k)
                a=time.perf_counter_ns()-start
                for j in active:require(tick(cells[j],words[BATCH*(k-1)+j]),'tick')
                if k in (10,STEPS):
                    group=[j for j in active if labels[j]==int(k==STEPS)]
                    times={}
                    for j in group:
                        ta=time.perf_counter_ns()-start
                        require(latch(cells[j]),'latch')
                        times[j]=(ta,time.perf_counter_ns()-start)
                    for j in group:
                        require(read(cells[j],C.byref(out[j])),'read')
                        state=out[j].value
                        observations.append([b*BATCH+j+1,['short','long'][labels[j]],*times[j],'ABC'[state],decide(state)])
                    active=[j for j in active if j not in group]
                batch.append([b+1,k,a,time.perf_counter_ns()-start])
            tx.writerows(batch);ox.writerows(sorted(observations));obs.flush();ticks.flush()
            if b%8==7:print('Finished',b+1,'of',ROUNDS,'batches',flush=True)
def replay(d):
    sys.path.insert(0,str(root.parent/'experiment'))
    from binomial import upper_tail
    from decimal import Decimal
    data=get_random(d)
    require(len(data)==ROUNDS*BATCH*(1+STEPS*4),'word count')
    txt=(root.parent/'digital'/'thresholds.h').read_text(encoding='ascii')
    cuts=[tuple(map(int,t)) for t in re.findall(r'\{(\d+)u,\s*(\d+)u\}',txt)]
    require(len(cuts)==3,'thresholds')
    rows=list(csv.DictReader((d/'observed.csv').read_text().splitlines()))
    ticks=list(csv.DictReader((d/'ticks.csv').read_text().splitlines()))
    require(len(ticks)==ROUNDS*STEPS and len(rows)==ROUNDS*BATCH,'sample count')
    late=0;right=0;maxlag=0;total=0
    for i,r in enumerate(ticks):
        b,k=divmod(i,STEPS)
        require((int(r['batch']),int(r['step']))==(b+1,k+1),'order')
        a,z=int(r['start_ns']),int(r['end_ns'])
        require((k+1)*NS<=a<=z and (k==0 or a>=int(ticks[i-1]['end_ns'])),'tick bracket')
        late+=int(z>=(k+2)*NS);maxlag=max(maxlag,z-(k+1)*NS)
    for b in range(ROUNDS):
        labels,words=unpack(data,b)
        for j,w in enumerate(labels):
            i=b*BATCH+j
            k=200 if w else 10
            x=0
            for z in range(k):
                u=words[z*BATCH+j]
                x=sum(u>=q for q in cuts[x])
            r=rows[i]
            t=ticks[b*STEPS+k-1]
            require(int(t['start_ns'])<=int(r['latch_from_ns'])<=int(r['latch_to_ns'])<=int(t['end_ns']),'latch outside step')
            require(int(r['trial_id'])==i+1 and r['target']==['short','long'][w] and r['state']=='ABC'[x]
                    and r['prediction']==['short','short','long'][x],'endpoint mismatch')
            right+=int(w==(x==2))
            total+=k
    lo,hi=upper_tail(len(rows),right,Decimal('0.91'))
    return dict(source='live_cpu_digital',total=len(rows),correct=right,accuracy=right/len(rows),
         input_sha=sha(data),ticks_checked=len(ticks),live_calls=total,replayed_rows=len(rows),max_step_lag_ns=maxlag,
         missed_deadlines=late,p_upper_vs_91=str(hi),pass_predeclared_test=(late==0 and hi<Decimal('0.025')))
if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('command',choices=['freeze','record','replay'])
    a.add_argument('run',type=Path)
    a.add_argument('--bridge',type=Path)
    a.add_argument('--sha')
    args=a.parse_args()
    if args.command=='freeze':freeze(args.run)
    else:
        read_plan(args.run,args.sha)
        if args.command=='record':
            require(args.bridge,'supply a locally built bridge')
            record(args.run,args.bridge)
        print(json.dumps(replay(args.run),indent=2))
