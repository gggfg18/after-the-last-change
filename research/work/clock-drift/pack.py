"""Recreate the results without external services; pack only declared outputs."""
import os,sys,json,subprocess as sp,hashlib
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parents[2]
os.chdir(root)
old=Path('work/infinite-change');v2=Path('work/rare-directions');v3=Path('work/lasting-record');p=Path('work/clock-drift');out=Path('outputs')
scripts=['waiting.py','age.py','paired.py','jitter.py','four-blind.py','self-reference.py','three-fields.py','finite-future.py','stable.py','build.py','registry.py']
logs=[]
for script in scripts:
   c=sp.run([sys.executable,'-B','-W','error','-u',str(p/script)],env={**os.environ,'PYTHONUTF8':'1'},stdout=sp.PIPE,stderr=sp.STDOUT)
   l=c.stdout.decode('utf8','replace').replace('\r','')
   print(script,c.returncode, l if script in ['build.py','registry.py','certificate.py'] or c.returncode else 'OK')
   c.check_returncode()
   logs.append(script+'\n'+l)
(p/'checks.txt').write_text('\n'.join(logs),'utf8')
names=scripts+['opening.html','signals.html','record.html','style.css','charts.js','references.json','checks.txt','pack.py']
files={p/s for s in names}
files.add(v2/'current.md');files.add(v3/'current.md');files.update(p.glob('*.md'));files.update((old/'package/dist/fonts').glob('*.woff2'))
files.update(old/s for s in ['package/LICENSE','package/dist/katex.min.css','package/dist/katex.min.js','previous-cosmos.md','previous-clock.md','previous-late.md','previous-record.md','current.md'])
files.update(Path(s) for s in json.loads((p/'references.json').read_text('utf8')))
files.update(out/s for s in ['No-Timestamps.pdf','No-Timestamps.html','Time-Without-Clocks.pdf','Age-and-Direction.pdf','After-Any-Wait.pdf','Clock-Precision.pdf','Proof-Register-v3.json','Proof-Register-v4.html','Proof-Register-v4.json'])
assert all(f.is_file() and f.resolve().is_relative_to(root) for f in files)
docs={f.as_posix():f.read_bytes() for f in sorted(files)}
docs['README.txt']='建议先看 outputs/After-Any-Wait.pdf 的五页核心论证。打开 outputs/No-Timestamps.html 读 22 页交互图解，或看同名 PDF。可分读第 1 至 7 页 Time-Without-Clocks.pdf、第 8 至 14 页 Clock-Precision.pdf、第 15 至 18 页 Age-and-Direction.pdf、第 18 至 22 页 After-Any-Wait.pdf。离线清单 outputs/Proof-Register-v4.html 继承 194 条，新增 T01 至 T44，共 238 条，含条件证明、反例与界限。每条可由编号查看假设、证明与相关资料。研究进度、局限和复算步骤见 work/clock-drift/research-log.md。请先解压并保留目录结构。'.encode()
import re,posixpath
for part in ['No-Timestamps','Proof-Register-v4']:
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
dst=out/'No-Timestamps-Research.zip'
with ZipFile(dst,'w',compression=ZIP_DEFLATED) as z:
    for k,v in docs.items():z.writestr(k,v)
with ZipFile(dst) as z:
    assert z.testzip() is None
    for k,v in docs.items():assert z.read(k)==v
    for line in z.read('sha256.txt').decode().splitlines():
        h,k=line.split('  ')
        assert hashlib.sha256(z.read(k)).hexdigest()==h
print(dst,len(docs),'files',dst.stat().st_size,'bytes; verified.')
