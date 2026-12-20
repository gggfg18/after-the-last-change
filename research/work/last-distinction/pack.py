"""Recreate the results without external services; pack only declared outputs."""
import os,sys,json,subprocess as sp,hashlib
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parents[2]
os.chdir(root)
p=Path('work/last-distinction')
out=Path('outputs')
scripts=["paired-energy.py","joint-window.py","exact-edge.py","critical-front.py","charged-record.py","recheck-cost.py","repeat-test.py","registry.py","build.py"]
logs=[]
for script in scripts:
   c=sp.run([sys.executable,'-B','-W','error','-u',str(p/script)],env={**os.environ,'PYTHONUTF8':'1','OPENBLAS_NUM_THREADS':'1'},stdout=sp.PIPE,stderr=sp.STDOUT)
   l=c.stdout.decode('utf8','replace').replace('\r','')
   print(script,c.returncode, l if script in ['build.py','registry.py','certificate.py'] or c.returncode else 'OK')
   c.check_returncode()
   logs.append(script+'\n'+l)
(p/'checks.txt').write_text('\n'.join(logs),'utf8')
files={p/k for k in scripts+["guide.html","style.css","charts.js","checks.txt","references.json","pack.py","archive.json","current.md","research-log.md","paper.py","paired-energy.md","joint-window.md","exact-edge.md","critical-front.md","charged-record.md","recheck-cost.md","repeat-test.md"]}
prior=json.loads((p/'archive.json').read_text('utf8'))
for k,h in prior.items():
    item=Path(k)
    assert item.resolve().is_relative_to(root) and hashlib.sha256(item.read_bytes()).hexdigest()==h,k
    files.add(item)
files.update(Path(f) for f in json.loads((p/'references.json').read_text('utf8')))
files.update(out/f for f in ['Proof-Register-v21.json','Proof-Register-v21.html','Last-Distinction-v21.html','Last-Distinction-v21.pdf','Distinction-Results-v21.pdf','Last-Distinction-v21-Proofs.pdf','Flag-Cost-v21.pdf','Can-Change-End-v21.pdf'])
assert all(f.is_file() and f.resolve().is_relative_to(root) for f in files)
docs={f.as_posix():f.read_bytes() for f in sorted(files)}
docs['README.txt']='解压后先读 outputs/Distinction-Results-v21.pdf 两页主论证或 Last-Distinction-v21.pdf 八页图解。八页图解同名 HTML 可互动。独立的本版证明见 Last-Distinction-v21-Proofs.pdf，E、F 两篇另有 Flag-Cost-v21.pdf。核心 G 篇另见 Can-Change-End-v21.pdf。全篇证明在 outputs/Proof-Register-v21.html。重返问题说明及复核见 work/last-distinction/research-log.md。其余文件按原层次保留。'.encode()
import re,posixpath
anchors={}
for part in ['Proof-Register-v21','Last-Distinction-v21','Proof-Register-v20','Closed-Future-v20','Proof-Register-v19','Fading-Evidence-v19','Proof-Register-v18','Energy-Room-v18','Proof-Register-v17','Finite-Vault-v17','Proof-Register-v16','Inside-Order-v16','Proof-Register-v15','Last-Clock-v15','Proof-Register-v14','Waiting-Time-v14','Proof-Register-v13','Future-Information-v13','Proof-Register-v12','Finite-History-v12','Proof-Register-v11','Horizon-Clock-v11','Proof-Register-v10','Internal-Time-v10','Proof-Register-v9','Time-from-Events-v9','Time-Equivalence','Proof-Register-v8-plus','Readable-Time-v8','Proof-Register-v8']:
    fn='outputs/'+part+'.html'
    content=docs[fn].decode()
    for path in re.findall('href="(.*?)"',content.split('<script>')[0]):
        if path.startswith(('https:','http:','data:')):continue
        target,_,anchor=path.partition('#')
        full=posixpath.normpath('outputs/'+target) if target else fn
        assert full in docs,(part,path)
        if anchor:
            if full not in anchors:anchors[full]=set(re.findall(r"""id=["']([^"']+)["']""",docs[full].decode()))
            assert anchor in anchors[full],(path,full)
print('All local routes present')
docs['sha256.txt']=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in docs.items()).encode()
dst=out/'Last-Distinction-v21-Research.zip'
with ZipFile(dst,'w',compression=ZIP_DEFLATED) as z:
    for k,v in docs.items():z.writestr(k,v)
with ZipFile(dst) as z:
    assert z.testzip() is None
    for k,v in docs.items():assert z.read(k)==v
    for line in z.read('sha256.txt').decode().splitlines():
        h,k=line.split('  ')
        assert hashlib.sha256(z.read(k)).hexdigest()==h
print(dst,len(docs),'files',dst.stat().st_size,'bytes; verified.')
