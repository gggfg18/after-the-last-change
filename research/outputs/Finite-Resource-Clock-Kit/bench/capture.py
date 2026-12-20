"""Real host latency sampling plus a simulated CTMC. No physical energy measurements.
python capture.py record --run new_folder
python capture.py replay --run new_folder
The classifier sees only the state. Collection freezes the two times before assigning labels.
"""
from pathlib import Path
import argparse,sys,time,hashlib,secrets,json,random,csv,io,math,platform
from datetime import datetime,timezone
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"experiment"))
from preregister import load_plan
def sha(data):return hashlib.sha256(data).hexdigest()
def dump(o):return (json.dumps(o,indent=2,sort_keys=True)+'\n').encode()
def create(path,b):
    with path.open("xb") as f:f.write(b)
def check(cond,msg):
    if not cond:raise ValueError(msg)
def manifest(path):
    plan,h=load_plan(path/'plan.json')
    check(plan['n']==4096 and plan['source']=='emulated' and
          plan['states']=={'short':['A','B'],'long':['C']} and
          plan['windows_s']=={'short':['0.09','0.11'],'long':['1.99','2.01']},'unexpected protocol')
    return dict(protocol_sha256=h,program_sha256=sha(Path(__file__).read_bytes()),
                rates_AB_BA_BC_CB=[3,0.5,4,0.1],start_state="A",batch_size=64,batches=64,
                data_kind='emulated',rng='Independent MT streams per trial, from separate random masters for labels and paths',
                schedule='Collect 64 pairs of actual latencies first. No selection or replacement. Each trial receives one fair label and one path. Read once at selected latency.',
                invalid='Any out-of-window latency (even unselected) invalidates confirmatory use. Preserve all rows.')
def sample(start,offset):
    target=start+offset
    while True:
        now=time.perf_counter_ns()
        if now>=target:return now-start
        if target-now>1_000_000:time.sleep((target-now-800_000)*1e-9)
def draw(key,i):
    return random.Random(int(sha(bytes.fromhex(key)+i.to_bytes(4,'big')),16))
def state(rng,elapsed):
    x=0
    t=0.0
    while True:
        t+=rng.expovariate([3.,4.5,.1][x])
        if t>elapsed:return "ABC"[x]
        x=1 if x!=1 else (0 if rng.random()<1/9 else 2)
def decode(x):
    return 'long' if x=='C' else 'short'
def generate(path,m):
    raw=(path/'latency.csv').read_bytes()
    seeds=json.loads((path/'seeds.json').read_bytes())
    check(sha(raw)==seeds['latency_sha256'],'measurement hash mismatch')
    check(seeds['protocol_sha256']==m['protocol_sha256'],'plan mismatch')
    rows=list(csv.DictReader(io.StringIO(raw.decode())))
    check(len(rows)==64,'incomplete series')
    out=io.StringIO()
    writer=csv.writer(out,lineterminator='\n')
    writer.writerow(['trial_id','source','target','elapsed_s','state','prediction'])
    valid=True
    for j,row in enumerate(rows):
        check(int(row['batch'])==j+1,'batch order')
        t0,t1=int(row['short_ns']),int(row['long_ns'])
        valid=valid and 90_000_000<=t0<=110_000_000 and 1_990_000_000<=t1<=2_010_000_000
        for h in range(64):
            i=j*64+h+1
            label=draw(seeds['label_key'],i).getrandbits(1)
            ns=(t0,t1)[label]
            x=state(draw(seeds['path_key'],i),ns*1e-9)
            y=decode(x)
            writer.writerow([i,'emulated',('short','long')[label],'%d.%09d'%divmod(ns,10**9),x,y])
    return out.getvalue().encode(),valid
def record(path,m):
    check((path/'design.json').read_bytes()==dump(m),'freeze design first')
    create(path/'environment.json',dump(dict(utc=datetime.now(timezone.utc).isoformat(),
           python=platform.python_version(),clock=vars(time.get_clock_info('perf_counter')))))
    with (path/'latency.csv').open('x',encoding='ascii',newline='') as f:
        f.write('batch,short_ns,long_ns\n')
        for j in range(64):
            start=time.perf_counter_ns()
            a=sample(start,100_000_000)
            b=sample(start,2_000_000_000)
            f.write(f'{j+1},{a},{b}\n'); f.flush()
            if j%8==7:print('Recorded',j+1,'of 64 time pairs',flush=True)
    create(path/'seeds.json',dump(dict(protocol_sha256=m['protocol_sha256'],latency_sha256=sha((path/'latency.csv').read_bytes()),
           path_key=secrets.token_hex(32),label_key=secrets.token_hex(32))))
    trials,valid=generate(path,m)
    create(path/'trials.csv',trials)
    print('trials SHA256',sha(trials),'all time pairs in plan',valid)
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('mode',choices=['freeze','record','replay'])
    ap.add_argument('--run',type=Path,required=True)
    a=ap.parse_args()
    path=a.run
    m=manifest(path)
    if a.mode=='freeze':
        create(path/'design.json',dump(m))
        print('Design SHA256',sha(dump(m)))
    elif a.mode=='record':record(path,m)
    else:
        check((path/'design.json').read_bytes()==dump(m),'protocol or program mismatch')
        data,ok=generate(path,m)
        check(data==(path/'trials.csv').read_bytes(),'does not reproduce')
        print('All 4096 emulated rows reconstructed',sha(data),'all latency pairs in prescribed windows',ok)
        check(ok,'outside predeclared windows')
if __name__=='__main__':main()
