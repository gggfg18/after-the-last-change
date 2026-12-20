"""Recreate the results without external services; pack only declared outputs."""
import os,sys,json,subprocess as sp,hashlib
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parents[2]
os.chdir(root)
old=Path('work/infinite-change');p=Path('work/rare-directions');out=Path('outputs')
scripts=['verify.py','three.py','four.py','no-drift.py','ladder.py','hidden.py','auto.py','sharp.py','memory.py','median.py','tilt.py','joint.py','build.py','registry.py']
logs=[]
for script in scripts:
   c=sp.run([sys.executable,'-B','-W','error','-u',str(p/script)],env={**os.environ,'PYTHONUTF8':'1'},stdout=sp.PIPE,stderr=sp.STDOUT)
   l=c.stdout.decode('utf8','replace').replace('\r','')
   print(script,c.returncode, l if script in ['build.py','registry.py','certificate.py'] or c.returncode else 'OK')
   c.check_returncode()
   logs.append(script+'\n'+l)
(p/'checks.txt').write_text('\n'.join(logs),'utf8')
names=scripts+['opening.html','price.html','counter.html','style.css','charts.js','references.json','checks.txt','pack.py']
files={p/s for s in names}
files.update(p.glob('*.md'));files.update((old/'package/dist/fonts').glob('*.woff2'))
files.update(old/s for s in ['package/LICENSE','package/dist/katex.min.css','package/dist/katex.min.js','previous-cosmos.md','previous-clock.md','previous-late.md','previous-record.md','current.md'])
files.update(Path(s) for s in json.loads((p/'references.json').read_text('utf8')))
files.update(out/s for s in ['Hundredth-Step.pdf','Hundredth-Step.html','First-Hundred.pdf','Direction-Proof.pdf','Proof-Register.json','Proof-Register-v2.html','Proof-Register-v2.json'])
assert all(f.is_file() and f.resolve().is_relative_to(root) for f in files)
docs={f.as_posix():f.read_bytes() for f in sorted(files)}
docs['README.txt']='从 outputs/Hundredth-Step.html 打开 18 页交互图解，或读同名 PDF。四页短读为 First-Hundred.pdf，第 5 至 18 页为 Direction-Proof.pdf。完整命题清单见 outputs/Proof-Register-v2.html，保留第一版 140 项，新增 N21–N44，共 164 项。旧证明沿清单中的链接查阅。研究增量、假设、证据、局限及复算方法见 work/rare-directions/research-log.md。请保留解压后的目录层次。'.encode()
docs['sha256.txt']=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in docs.items()).encode()
dst=out/'Hundredth-Step-Research.zip'
with ZipFile(dst,'w',compression=ZIP_DEFLATED) as z:
    for k,v in docs.items():z.writestr(k,v)
with ZipFile(dst) as z:
    assert z.testzip() is None
    for k,v in docs.items():assert z.read(k)==v
    for line in z.read('sha256.txt').decode().splitlines():
        h,k=line.split('  ')
        assert hashlib.sha256(z.read(k)).hexdigest()==h
print(dst,len(docs),'files',dst.stat().st_size,'bytes; verified.')
