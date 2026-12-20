"""Recreate the results without external services; pack only declared outputs."""
import os,sys,json,subprocess as sp,hashlib
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parents[2]
os.chdir(root)
old=Path('work/infinite-change');v2=Path('work/rare-directions');v3=Path('work/lasting-record');v4=Path('work/clock-drift');v5=Path('work/silent-time');v6=Path('work/internal-reader');v7=Path('work/update-budget');v8=Path('work/late-universe');p=Path('work/time-equivalence');out=Path('outputs')
scripts=['grid.py','periods.py','registry.py','build.py']
logs=[]
for script in scripts:
   c=sp.run([sys.executable,'-B','-W','error','-u',str(p/script)],env={**os.environ,'PYTHONUTF8':'1','OPENBLAS_NUM_THREADS':'1'},stdout=sp.PIPE,stderr=sp.STDOUT)
   l=c.stdout.decode('utf8','replace').replace('\r','')
   print(script,c.returncode, l if script in ['build.py','registry.py','certificate.py'] or c.returncode else 'OK')
   c.check_returncode()
   logs.append(script+'\n'+l)
(p/'checks.txt').write_text('\n'.join(logs),'utf8')
names=scripts+['reader.html','style.css','demo.js','references.json','checks.txt','pack.py']
files={p/s for s in names}
archive=out/'Readable-Time-v8-Research.zip'
if archive.is_file():
    with ZipFile(archive) as oldzip:
        files.update(Path(k) for k in oldzip.namelist() if k not in ('README.txt','sha256.txt'))
else:
    files.update(v8.glob('*.py'));files.update(v8.glob('*.md'))
    files.update(v8/k for k in ['opening.html','signals.html','record.html','charts.js','style.css','references.json','checks.txt'])
    files.update(Path(s) for s in json.loads((v8/'references.json').read_text('utf8')))

files.add(v7/'current.md');files.add(v6/'current.md');files.add(v5/'current.md');files.add(v2/'current.md');files.add(v4/'current.md');files.add(v3/'current.md');files.update(p.glob('*.md'));files.update((old/'package/dist/fonts').glob('*.woff2'))
files.update(old/s for s in ['package/LICENSE','package/dist/katex.min.css','package/dist/katex.min.js','previous-cosmos.md','previous-clock.md','previous-late.md','previous-record.md','current.md'])
files.update(Path(s) for s in json.loads((p/'references.json').read_text('utf8')))
files.update(out/s for s in ['Time-Equivalence.html','Time-Equivalence.pdf','Proof-Register-v8-plus.html','Proof-Register-v8-plus.json','Readable-Time-v8.pdf','Readable-Time-v8.html','What-Survives.pdf','Proof-Register-v7.json','Proof-Register-v8.html','Proof-Register-v8.json'])
assert all(f.is_file() and f.resolve().is_relative_to(root) for f in files)
docs={f.as_posix():f.read_bytes() for f in sorted(files)}
docs['README.txt']='解压后保留目录。先读 outputs/Time-Equivalence.pdf 或打开同名 HTML 调整两张图。完整清单为 outputs/Proof-Register-v8-plus.html。原第八版图解和研究文件也在包中。补论与复核见 work/time-equivalence/research-log.md。'.encode()
import re,posixpath
for part in ['Time-Equivalence','Proof-Register-v8-plus','Readable-Time-v8','Proof-Register-v8']:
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
dst=out/'Time-Equivalence-Research.zip'
with ZipFile(dst,'w',compression=ZIP_DEFLATED) as z:
    for k,v in docs.items():z.writestr(k,v)
with ZipFile(dst) as z:
    assert z.testzip() is None
    for k,v in docs.items():assert z.read(k)==v
    for line in z.read('sha256.txt').decode().splitlines():
        h,k=line.split('  ')
        assert hashlib.sha256(z.read(k)).hexdigest()==h
print(dst,len(docs),'files',dst.stat().st_size,'bytes; verified.')
