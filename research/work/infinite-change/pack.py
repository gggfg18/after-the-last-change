"""Recreate the results without external services; pack only declared outputs."""
import os,sys,json,subprocess as sp,hashlib
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parents[2]
os.chdir(root)
p=Path('work/infinite-change');out=Path('outputs')
scripts=['basins.py','certificate.py','event.py','dissipation.py','reset.py','entropy.py','photons.py','jumps.py','build.py','registry.py']
logs=[]
for script in scripts:
   c=sp.run([sys.executable,'-B','-W','error','-u',str(p/script)],env={**os.environ,'PYTHONUTF8':'1'},stdout=sp.PIPE,stderr=sp.STDOUT)
   l=c.stdout.decode('utf8','replace').replace('\r','')
   print(script,c.returncode, l if script in ['build.py','registry.py','certificate.py'] or c.returncode else 'OK')
   c.check_returncode()
   logs.append(script+'\n'+l)
(p/'checks.txt').write_text('\n'.join(logs),'utf8')
names=scripts+['opening.html','proof.html','energy.html','trigger.html','drive.html','end.html','style.css','charts.js','bounds.json','references.json','checks.txt','pack.py','package/LICENSE','package/dist/katex.min.css','package/dist/katex.min.js']
files={p/s for s in names}
files.update(p.glob('*.md'));files.update((p/'package/dist/fonts').glob('*.woff2'))
files.update(Path(s) for s in json.loads((p/'references.json').read_text('utf8')))
files.update(out/s for s in ['Last-Transition.html','Last-Transition.pdf','One-Last-Jump.pdf','Finite-Fuel.pdf','Proof-Register.html','Proof-Register.json'])
assert all(f.is_file() and f.resolve().is_relative_to(root) for f in files)
docs={f.as_posix():f.read_bytes() for f in sorted(files)}
docs['README.txt']='从 outputs/Proof-Register.html 打开 140 条可检索的研究记录，N01–N20 是本轮结果。正文为 Last-Transition.pdf 及离线交互版 Last-Transition.html。六页短读见 One-Last-Jump.pdf，十页资源专题见 Finite-Fuel.pdf。work/infinite-change/research-log.md 载明增量、未解边界和复算方法。压缩包保留清单直接引用的旧证明片段，未包含早期项目的所有其他附件。复算无需联网下载网页资源。'.encode()
docs['sha256.txt']=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in docs.items()).encode()
dst=out/'Last-Transition-Research.zip'
with ZipFile(dst,'w',compression=ZIP_DEFLATED) as z:
    for k,v in docs.items():z.writestr(k,v)
with ZipFile(dst) as z:
    assert z.testzip() is None
    for k,v in docs.items():assert z.read(k)==v
    for line in z.read('sha256.txt').decode().splitlines():
        h,k=line.split('  ')
        assert hashlib.sha256(z.read(k)).hexdigest()==h
print(dst,len(docs),'files',dst.stat().st_size,'bytes; verified.')
