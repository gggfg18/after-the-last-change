"""Run offline checks on an extracted copy. Does not overwrite any measurement."""
from pathlib import Path
from tempfile import TemporaryDirectory
import sys,subprocess as sp,hashlib,json,re,os
ROOT=Path(__file__).resolve().parent
os.chdir(ROOT)
os.environ.update(PYTHONUTF8='1',PYTHONDONTWRITEBYTECODE='1')
bench=Path('bench/series01')
live=Path('live/series01')
plan='80a7f520c9df83c253b619f5d29443cfdd72a5a8a6551c24e6073087aae3b070'
pin='17e03a25f02752e87a0fcf2a51c626a7dd902ae32b272d87eab78d94cbd8dbd7'
def demand(cond,msg):
    if not cond:raise RuntimeError(msg)
def read(f):return json.loads(Path(f).read_text(encoding='utf-8-sig'))
def call(*args,directory=ROOT):
    p=sp.run([sys.executable,'-X','utf8','-B',*map(str,args)],cwd=directory,stdout=sp.PIPE,stderr=sp.PIPE)
    if p.returncode:
        raise RuntimeError(str(args)+'\n'+(p.stdout+p.stderr).decode('utf8','replace')[-2800:])
    return (p.stdout+p.stderr).decode('utf8').replace('\r\n','\n')
def same(a,b):
    if type(a)!=type(b):return False
    if isinstance(a,dict):return a.keys()==b.keys() and all(same(a[k],b[k]) for k in a)
    if isinstance(a,list):return len(a)==len(b) and all(same(x,y) for x,y in zip(a,b))
    if isinstance(a,float):return abs(a-b)<1e-10
    return a==b
def main():
    if Path('SHA256SUMS').exists():
        lines=Path('SHA256SUMS').read_text('utf8').splitlines()
        for s in lines:
            h,f=s.split('  ',1)
            demand(hashlib.sha256(Path(f).read_bytes()).hexdigest()==h,'file changed '+f)
        print('Verified SHA-256 of',len(lines),'packaged files.')
    counts=0
    for folder in ['theory','cert','experiment','learning','rc']:
        t=call('-m','unittest','discover',directory=folder)
        count=int(re.search(r'Ran (\d+) test',t).group(1))
        demand(count>0 and 'OK' in t,folder)
        counts+=count
        print('PASS',folder,count,'tests')
    print('Unit tests:',counts)
    approx=call('theory/limits.py')
    demand(approx.strip()==Path('theory/verified.csv').read_text('utf-8-sig').strip(),'adjacent bounds')
    demand(same(json.loads(call('theory/design.py')),read('theory/catalog-results.json')),'catalog optimum')
    print('PASS adjacent dimensions, all 11 directed comparisons, and cost catalog')
    print(call('cert/certificate.py').strip())
    print(call('cert/low_cost.py').strip())
    print(call('bench/capture.py','replay','--run',bench).strip())
    demand(hashlib.sha256((bench/'design.json').read_bytes()).hexdigest()=='fd2c82bd8582f3562869aeb48503068da082e7e263f79b4e7411550d3559e86f','bench manifest')
    with TemporaryDirectory() as td:
        args=['--plan',bench/'plan.json','--csv',bench/'trials.csv','--plan-sha256',plan]
        p=Path(td)/'report.json'
        call('experiment/evaluate.py',*args,'--out',p)
        demand(read(p)==read(bench/'report.json'),'simulation report')
        demand(json.loads(call('theory/dimension.py',*args))==read(bench/'dimension.json'),'size test')
        f=call('experiment/power.py','--plan',bench/'plan.json','--clock','robust','--p1','.9283455')
        demand(json.loads(f)==read(bench/'power.json'),'power report')
    print('PASS simulated endpoint experiment, pre-fixed rules, dimension test, power')
    d=call('digital/certify.py')
    demand('PASS' in d,'digital bounds')
    r=json.loads(call('live/online.py','replay',live,'--sha',pin))
    demand(r==read(live/'result.json') and r['correct']==1957 and r['missed_deadlines']==0,'live C replay')
    print('PASS digital integer bounds, 2048 endpoints and 6400 recorded host deadlines')
    f=call('field/replay.py')
    demand(all(x in f for x in ['one per device 12 / 12','one per device 11 / 12','one per device 10 / 10']),'replay voltage')
    print('PASS extract from third-party measured voltages, raw & normalized, and brand sensitivity check')
    print('Offline checks complete. No fresh hardware measurements or external peer review.')
if __name__=='__main__':main()
