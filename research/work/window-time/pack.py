"""Recreate the results without external services; pack only declared outputs."""
import os,sys,json,subprocess as sp,hashlib
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parents[2]
os.chdir(root)
p=Path('work/window-time')
out=Path('outputs')
scripts=["prefix-cost.py","shifted-gates.py","slow-pulses.py","price-tests.py","phase-gates.py","count-pulses.py","thermal-map.py","vanishing.py","gap-kernel.py","gap-integrals.py","net-rate.py","pair-scale.py","quantum-past.py","registry.py","build.py"]
logs=[]
for script in scripts:
   c=sp.run([sys.executable,'-B','-W','error','-u',str(p/script)],env={**os.environ,'PYTHONUTF8':'1','OPENBLAS_NUM_THREADS':'1'},stdout=sp.PIPE,stderr=sp.STDOUT)
   l=c.stdout.decode('utf8','replace').replace('\r','')
   print(script,c.returncode, l if script in ['build.py','registry.py','certificate.py'] or c.returncode else 'OK')
   c.check_returncode()
   logs.append(script+'\n'+l)
(p/'checks.txt').write_text('\n'.join(logs),'utf8')
files={p/k for k in scripts+["guide.html","style.css","charts.js","checks.txt","references.json","pack.py","history.json","current.md","research-log.md","prefix-cost.md","shifted-gates.md","slow-pulses.md","cubic-limit.md","end-price.md","phase-gates.md","count-pulses.md","thermal-map.md","vanishing.md","gap-kernel.md","blank-time.md","net-rate.md","priced-gaps.md","pair-scale.md","quantum-past.md","table-past.md"]}
prior=json.loads((p/'history.json').read_text('utf8'))
for k,h in prior.items():
    item=Path(k)
    assert item.resolve().is_relative_to(root) and hashlib.sha256(item.read_bytes()).hexdigest()==h,k
    files.add(item)
files.update(Path(f) for f in json.loads((p/'references.json').read_text('utf8')))
files.update(out/f for f in ['Proof-Register-v14.json','Proof-Register-v14.html','Waiting-Time-v14.html','Waiting-Time-v14.pdf','Waiting-Results-v14.pdf'])
assert all(f.is_file() and f.resolve().is_relative_to(root) for f in files)
docs={f.as_posix():f.read_bytes() for f in sorted(files)}
docs['README.txt']='解压后先读 outputs/Waiting-Results-v14.pdf 两页主论证或 Waiting-Time-v14.pdf 八页图解。同名 HTML 可互动。全篇证明在 outputs/Proof-Register-v14.html。重返问题说明及复核见 work/window-time/research-log.md。其余文件按原层次保留。'.encode()
import re,posixpath
for part in ['Proof-Register-v14','Waiting-Time-v14','Proof-Register-v13','Future-Information-v13','Proof-Register-v12','Finite-History-v12','Proof-Register-v11','Horizon-Clock-v11','Proof-Register-v10','Internal-Time-v10','Proof-Register-v9','Time-from-Events-v9','Time-Equivalence','Proof-Register-v8-plus','Readable-Time-v8','Proof-Register-v8']:
    fn='outputs/'+part+'.html'
    content=docs[fn].decode()
    for path in re.findall('href="(.*?)"',content.split('<script>')[0]):
        if path.startswith(('https:','http:','data:')):continue
        target,_,anchor=path.partition('#')
        full=posixpath.normpath('outputs/'+target) if target else fn
        assert full in docs,(part,path)
        if anchor:
            dc=docs[full].decode()
            assert ('id="'+anchor+'"') in dc or ("id='"+anchor+"'") in dc,(path,full)
print('All local routes present')
docs['sha256.txt']=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in docs.items()).encode()
dst=out/'Waiting-Time-v14-Research.zip'
with ZipFile(dst,'w',compression=ZIP_DEFLATED) as z:
    for k,v in docs.items():z.writestr(k,v)
with ZipFile(dst) as z:
    assert z.testzip() is None
    for k,v in docs.items():assert z.read(k)==v
    for line in z.read('sha256.txt').decode().splitlines():
        h,k=line.split('  ')
        assert hashlib.sha256(z.read(k)).hexdigest()==h
print(dst,len(docs),'files',dst.stat().st_size,'bytes; verified.')
