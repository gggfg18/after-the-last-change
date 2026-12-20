"""Run at project root. Only write to this audit directory and to temporary copies."""
from pathlib import Path
from zipfile import ZipFile
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import sys,os,subprocess,re,json,tempfile,shutil
p=Path(__file__).resolve().parent
root=p.parents[1]
out=root/'outputs'
versions=[str(j)+a for j in range(28,52) for a in (['','a'] if j in (41,42,43,47) else [''])]
L=[]
zips=[]
info={}
for v in versions:
    f=out/('Proof-Register-v'+v+'.json')
    new=json.loads(f.read_text('utf-8'))
    if L:assert new[-len(L):]==L
    info[v]=[len(new),len(new)-len(L) if L else None,new[0]['id'],new[0]['source']]
    L=new
    zips.append(next(out.glob('*-v'+v+'-Research.zip'),None))
assert (len(L),len(L)-info['28'][0])==(3552,1709)
assert len(set(x['id'] for x in L))==len(L)
assert all((root/x['source']).is_file() for x in L)
print('Snapshots, intact transitions, baseline, end, delta:',len(info),len(info)-1,info['28'][0],len(L),len(L)-info['28'][0])
titles=Counter(x['title'] for x in L)
texts=Counter(re.sub(r'\s*\[.*?\]\(.*?\)','',x['entry']).strip() for x in L)
print('Exact duplicate titles, summaries after stripping links:', len(L)-len(titles),len(L)-len(texts))
print('IDs in audit by version',json.dumps(info,ensure_ascii=False))
print('Citations appearing by literal ID in indexed entry source files; ranges not expanded')
for key in ['Z01','RT77','QO66','NC54','AC91','R34','LC12']:
    counts={}
    for v in versions[1:]:
        src=(root/info[v][-1]).read_text('utf8')
        n=len(re.findall(r'(?<![A-Z])'+key+r'(?!\d)',src))
        if n: counts[v]=n
    print(key,counts)
print('Last complete research archives')
previous={}
for f in zips[-4:]:
    if f is None:continue
    with ZipFile(f) as z:
        table={k:h for h,k in [x.split('  ',1) for x in z.read('sha256.txt').decode().splitlines()] if k!='README.txt'}
        assert all(table[k]==h for k,h in previous.items())
        common=sum(z.getinfo(k).compress_size for k in previous)
        print(f.name,f.stat().st_size,len(table),'unchanged',len(previous),'compressed bytes inherited',common)
        if f==zips[-2]:
            assert table==json.loads((root/'work/causal-end/archive.json').read_text('utf8'))
            for k,h in table.items():
                assert h==sha256(z.read(k)).hexdigest()==sha256((root/k).read_bytes()).hexdigest(),k
        if f==zips[-1]:
            for k,h in table.items():
                assert h==sha256(z.read(k)).hexdigest()==sha256((root/k).read_bytes()).hexdigest(),k
        previous=table
print('Recorded 29–51 research ZIP checkpoints',sum(f is not None for f in zips[1:]),sum(f.stat().st_size for f in zips[1:] if f))
print('All research ZIP checkpoints',len(list(out.glob('*-Research.zip'))),sum(f.stat().st_size for f in out.glob('*-Research.zip')))
# Check known counterexample: fair coin, full rank incorrect next bit. At a finite observation cap the aggregate equality fails.
for n in [4,128,4096]:
    print('Expected transitions ending in bit 1 on a finite test with N roots',n,Fraction(n,2),Fraction(n,10))
print('Choose a history vs choose a root at height 0',Fraction(1,4)/Fraction(3,4),Fraction(1,2))
env={**os.environ,'OPENBLAS_NUM_THREADS':'1','PYTHONUTF8':'1'}
results=[]
with tempfile.TemporaryDirectory() as tmp:
    dst=Path(tmp)
    for sub in ['closed-grain','causal-end']:
        names = ['gravity','ordinal','recurrence','seed','unitary'] if sub=='closed-grain' else ['flow','geometry','graph','silent','stop']
        for name in names:
            test = root/'work'/sub/(name+'_test.py')
            copy=dst/test.name
            shutil.copyfile(test,copy)
            res=subprocess.run([sys.executable,'-B','-W','error',copy.name],env=env,cwd=dst,capture_output=True,timeout=110)
            log=(res.stdout+res.stderr).decode('utf8','replace').replace('\r','')
            results.append('\n## '+sub+'/'+test.name+'   '+sha256(copy.read_bytes()).hexdigest()+'\n'+log)
            print(sub,test.name,res.returncode)
            if res.returncode:print(log[-1400:])
            res.check_returncode()
        if sub in ('closed-grain','causal-end'):
            print('Reproduced curves.json byte-for-byte', (dst/'curves.json').read_bytes()==(root/'work'/sub/'curves.json').read_bytes())
assert len(results)==10
(p/'rerun.txt').write_text(''.join(results),encoding='utf-8')
print('All ten scripts passed, including examples only, no formal proof verification.')
