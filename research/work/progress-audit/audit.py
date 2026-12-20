"""Read v1–v19 and the 302 numbered log entries. Write a separate local review only."""
from pathlib import Path
import re, json, html, sys, subprocess, math
from collections import Counter
from fractions import Fraction

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
OUT = ROOT / 'outputs'
def read(p):
    return p.read_text(encoding="utf-8-sig")
versions = [1,2,3,4,5,6,7,8,"8-plus",9,10,11,12,13,14,15,16,17,18,19]
folders = """infinite-change rare-directions lasting-record clock-drift silent-time
internal-reader update-budget late-universe time-equivalence time-from-events
internal-comparison horizon-clock finite-history future-information window-time
noisy-gap inside-order finite-vault physical-room fading-evidence""".split()
index, seen, logs, stats = {}, [], [], []
for v, folder in zip(versions, folders, strict=True):
    stem='Proof-Register'+(f'-v{v}' if v!=1 else '')
    rows=json.loads(read(OUT/(stem+'.json')))
    data={r['id']:r for r in rows}
    assert len(data)==len(rows) and all(data[k]==a for k,a in index.items())
    diff=[x for x in data if x not in index]
    index=data
    log=ROOT/'work'/folder/'research-log.md'
    lines=[l for l in read(log).splitlines() if re.match(r'^\|\s*\d+\s*(?:\||·)',l)]
    nums=[]
    for line in lines:
        i=int(re.match(r'^\|\s*(\d+)',line)[1])
        nums.append(i)
        logs.append([i,str(v),line.strip().strip('|').replace(r'\|','∣').strip(),folder])
    seen.extend(nums)
    stats.append([v,min(nums),max(nums),len(diff),len(rows),folder])
assert seen==list(range(1,303))
assert len(index)==1176 and len(set(x['title'] for x in index.values()))==1176
assert sum(x[3] for x in stats[-4:])==227 and sum(x[3] for x in stats[-10:])==616
assert all((ROOT/r['source']).is_file() for r in index.values())
reg=read(OUT/'Proof-Register-v19.html')
assert all(f'<article id="{key}">' in reg for key in index)
# Exact finite counterchecks, independent of the old plotting and proof code.
# Full rotation is the identity, half a turn is visible. 2d(half)=d(identity)=0.
assert (1+1)%2==0 and (0+1)%2==1
# In the one-symbol, never-ending process the test in the abbreviated F40 passes.
finish,more=Fraction(0),Fraction(1)
assert finish*more==0 and more==1
# Identity semigroup is a nonzero map, with zero generator.
identity=((1,0),(0,1))
assert any(any(row) for row in identity) and tuple(tuple(sum(identity[i][j]*identity[j][k] for j in range(2)) for k in range(2)) for i in range(2))==identity
# Parity after a fresh independent bit cannot reveal a fixed earlier prefix.
for n in range(2,10):
    assert all({(2*p+z).bit_count()%2 for z in range(2)}=={0,1} for p in range(2**(n-1)))
# Rerun the archived exact arithmetic. No files are written to old directories.
base=ROOT/'work/release-rational/update/rational-clock'
runs={}
for name in ['three','rational','certify_spectrum']:
    result=subprocess.run([sys.executable,'-B','-X','utf8',name+'.py'],cwd=base,stdout=subprocess.PIPE,check=True)
    runs[name]=result.stdout.decode('utf-8').replace('\r\n','\n')
assert 'All constants verified' in runs['three']
assert 'A4 - A2 > 0.0000000000012094638858' in runs['rational']
assert 'accuracy gain [0.00000000000107881667957015' in runs['certify_spectrum']
# Links for the original rows. The summaries displayed below are supplementary.
review=read(HERE/'report.html')
def ref(m):
    k=m.group(1)
    assert k in index
    return f'<a class="id" href="Proof-Register-v19.html#{k}" title="{html.escape(index[k]["title"],quote=True)}" target="_blank">{k}</a>'
review=re.sub(r'@([A-Z]\d\d)\b', ref, review)
review=review.replace('<!--LOG-->',json.dumps(logs,ensure_ascii=False).replace('<',r'\u003c')).replace('<!--RUN-->',html.escape('\n'.join(runs.values())))
review=review.replace('<!--VERS-->', ''.join(f'<option value="{v}">v{v}　轮 {a}–{b}　新增 {diff} 条</option>' for v,a,b,diff,n,f in stats))
assert '<!--' not in review
(OUT/'Last-Change-Audit.html').write_text(review,encoding='utf-8')
print(len(index),'register entries,',len(seen),'log rows,',len(stats),'snapshots. Prior rows unchanged by ID across snapshots.')
print('v10–19: 616 additional entries. v16–19: 227. Arithmetic checks passed.')
