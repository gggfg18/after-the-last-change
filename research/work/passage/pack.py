"""Recreate the results without external services; pack only declared outputs."""
import os,sys,json,subprocess as sp,hashlib
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parents[2]
os.chdir(root)
p=Path('work/passage');out=Path('outputs')
scripts=['order.py','field-clock.py','sprinkled.py','lab.py','build.py']
logs=[]
for script in scripts:
   c=sp.run([sys.executable,'-B','-W','error','-u',str(p/script)],env={**os.environ,'PYTHONUTF8':'1'},stdout=sp.PIPE,stderr=sp.STDOUT)
   l=c.stdout.decode('utf8','replace').replace('\r','')
   print(script,c.returncode, l if script=='build.py' or c.returncode else 'OK')
   c.check_returncode()
   logs.append(script+'\n'+l)
(p/'checks.txt').write_text('\n'.join(logs),'utf8')
names=scripts+['opening.html','present.html','bias.html','clock.html','history.html','lab.html','style.css','charts.js','order.md','sprinkled.md','field-clock.md','reading.md','checks.txt','pack.py']
docs={f.as_posix():f.read_bytes() for f in [p/s for s in names]+[out/'Passage.html',out/'Passage.pdf',out/'Six-Events.pdf',out/'Common-Now.pdf',out/'Six-Events-Lab.html']}
docs['README.txt']='从 outputs/Six-Events-Lab.html 开始。六页主论证在 Six-Events.pdf，数学加强部分为 Common-Now.pdf。完整研究见 Passage.pdf，交互版 Passage.html 可离线打开。work/passage/reading.md 指向三篇数学附录与复算方法。所有数值都为模型计算。'.encode()
docs['sha256.txt']=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in docs.items()).encode()
dst=out/'Passage-Research.zip'
with ZipFile(dst,'w',compression=ZIP_DEFLATED) as z:
    for k,v in docs.items():z.writestr(k,v)
with ZipFile(dst) as z:
    assert z.testzip() is None
    for k,v in docs.items():assert z.read(k)==v
    for line in z.read('sha256.txt').decode().splitlines():
        h,k=line.split('  ')
        assert hashlib.sha256(z.read(k)).hexdigest()==h
print(dst,len(docs),'files',dst.stat().st_size,'bytes; verified.')
