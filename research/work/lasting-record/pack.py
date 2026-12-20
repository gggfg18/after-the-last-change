"""Recreate the results without external services; pack only declared outputs."""
import os,sys,json,subprocess as sp,hashlib
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parents[2]
os.chdir(root)
old=Path('work/infinite-change');v2=Path('work/rare-directions');p=Path('work/lasting-record');out=Path('outputs')
scripts=['arrival.py','faster.py','latch.py','meaning.py','reference.py','cosmos.py','field-test.py','two-samples.py','noise.py','three-check.py','build.py','registry.py']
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
files.add(v2/'current.md');files.update(p.glob('*.md'));files.update((old/'package/dist/fonts').glob('*.woff2'))
files.update(old/s for s in ['package/LICENSE','package/dist/katex.min.css','package/dist/katex.min.js','previous-cosmos.md','previous-clock.md','previous-late.md','previous-record.md','current.md'])
files.update(Path(s) for s in json.loads((p/'references.json').read_text('utf8')))
files.update(out/s for s in ['Last-Light.pdf','Last-Light.html','Echo.pdf','Record-Age.pdf','Proof-Register-v2.json','Proof-Register-v3.html','Proof-Register-v3.json'])
assert all(f.is_file() and f.resolve().is_relative_to(root) for f in files)
docs={f.as_posix():f.read_bytes() for f in sorted(files)}
docs['README.txt']='打开 outputs/Last-Light.html 读 18 页交互图解，或看同名 PDF。第 1 至 7 页可单读 Echo.pdf，第 11 至 14 页可单读 Record-Age.pdf。离线清单 outputs/Proof-Register-v3.html 继承 164 条，新增 S01–S30，共 194 条。每条可以从编号查到假设、证明与相关资料。研究进度、局限和复算步骤见 work/lasting-record/research-log.md。请保留目录结构。'.encode()
import re,posixpath
for part in ['Last-Light','Proof-Register-v3']:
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
dst=out/'Last-Light-Research.zip'
with ZipFile(dst,'w',compression=ZIP_DEFLATED) as z:
    for k,v in docs.items():z.writestr(k,v)
with ZipFile(dst) as z:
    assert z.testzip() is None
    for k,v in docs.items():assert z.read(k)==v
    for line in z.read('sha256.txt').decode().splitlines():
        h,k=line.split('  ')
        assert hashlib.sha256(z.read(k)).hexdigest()==h
print(dst,len(docs),'files',dst.stat().st_size,'bytes; verified.')
