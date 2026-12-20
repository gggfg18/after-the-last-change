"""Recreate the results without external services; pack only declared outputs."""
import os,sys,json,subprocess as sp,hashlib
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parents[2]
os.chdir(root)
old=Path('work/infinite-change');v2=Path('work/rare-directions');v3=Path('work/lasting-record');v4=Path('work/clock-drift');v5=Path('work/silent-time');v6=Path('work/internal-reader');p=Path('work/update-budget');out=Path('outputs')
scripts=["trigger.py","pathlaw.py","tree.py","mirror.py","improved.py","branch.py","retime.py","asymtree.py","exact.py","erasures.py","scale.py","thin.py","horizon.py","build.py","registry.py"]
logs=[]
for script in scripts:
   c=sp.run([sys.executable,'-B','-W','error','-u',str(p/script)],env={**os.environ,'PYTHONUTF8':'1','OPENBLAS_NUM_THREADS':'1'},stdout=sp.PIPE,stderr=sp.STDOUT)
   l=c.stdout.decode('utf8','replace').replace('\r','')
   print(script,c.returncode, l if script in ['build.py','registry.py','certificate.py'] or c.returncode else 'OK')
   c.check_returncode()
   logs.append(script+'\n'+l)
(p/'checks.txt').write_text('\n'.join(logs),'utf8')
names=scripts+['opening.html','signals.html','record.html','style.css','charts.js','references.json','checks.txt','pack.py']
files={p/s for s in names}
files.add(v6/'current.md');files.add(v5/'current.md');files.add(v2/'current.md');files.add(v4/'current.md');files.add(v3/'current.md');files.update(p.glob('*.md'));files.update((old/'package/dist/fonts').glob('*.woff2'))
files.update(old/s for s in ['package/LICENSE','package/dist/katex.min.css','package/dist/katex.min.js','previous-cosmos.md','previous-clock.md','previous-late.md','previous-record.md','current.md'])
files.update(Path(s) for s in json.loads((p/'references.json').read_text('utf8')))
files.update(out/s for s in ['Clock-Budget.pdf','Clock-Budget.html','How-Long-Can-It-Tick.pdf','Proof-Register-v6.json','Proof-Register-v7.html','Proof-Register-v7.json'])
assert all(f.is_file() and f.resolve().is_relative_to(root) for f in files)
docs={f.as_posix():f.read_bytes() for f in sorted(files)}
docs['README.txt']='请先解压，保留目录结构。先读 outputs/How-Long-Can-It-Tick.pdf 八页主论证。在 outputs/Clock-Budget.html 试用 7 张图，或读同名 PDF 全 18 页。点击网页版章节末尾编号可查看对应命题。outputs/Proof-Register-v7.html 为可检索的 406 条命题清单，继承上一版 340 条并增加 W01–W66，内含条件证明及反例。复核步骤及研究边界见 work/update-budget/research-log.md。'.encode()
import re,posixpath
for part in ['Clock-Budget','Proof-Register-v7']:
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
dst=out/'Clock-Budget-Research.zip'
with ZipFile(dst,'w',compression=ZIP_DEFLATED) as z:
    for k,v in docs.items():z.writestr(k,v)
with ZipFile(dst) as z:
    assert z.testzip() is None
    for k,v in docs.items():assert z.read(k)==v
    for line in z.read('sha256.txt').decode().splitlines():
        h,k=line.split('  ')
        assert hashlib.sha256(z.read(k)).hexdigest()==h
print(dst,len(docs),'files',dst.stat().st_size,'bytes; verified.')
