"""Recreate the results without external services; pack only declared outputs."""
import os,sys,json,subprocess as sp,hashlib
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parents[2]
os.chdir(root)
p=Path('work/time-geometry');out=Path('outputs')
scripts=['tube.py','field.py','finite.py','review.py','past.py','build.py']
logs=[]
for script in scripts:
   c=sp.run([sys.executable,'-B','-W','error','-u',str(p/script)],env={**os.environ,'PYTHONUTF8':'1'},stdout=sp.PIPE,stderr=sp.STDOUT)
   l=c.stdout.decode('utf8','replace').replace('\r','')
   print(script,c.returncode, l if script=='build.py' or c.returncode else 'OK')
   c.check_returncode()
   logs.append(script+'\n'+l)
(p/'checks.txt').write_text('\n'.join(logs),'utf8')
names=scripts+['empty.html','order.html','limits.html','volume.html','quantum.html','past.html','past.md','charts.js','style.css','checks.txt','tube.md','finite.md','field.md','reading.md','pack.py']
docs={f.as_posix():f.read_bytes() for f in [p/s for s in names]+[out/'Time-Geometry.html',out/'Time-Geometry.pdf',out/'Empty-Universe.pdf',out/'Last-Clock.pdf']}
docs['README.txt']='先看 outputs/Empty-Universe.pdf 六页核心证明。时钟的意义与有限读数见 outputs/Last-Clock.pdf。完整研究见 outputs/Time-Geometry.pdf，交互版 Time-Geometry.html 可离线打开。work/time-geometry/reading.md 包括结论、术语和复算说明，past.md、field.md、tube.md、finite.md 为四份数学附录，checks.txt 是运行日志。所有数值都是模型计算。'.encode()
docs['sha256.txt']=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in docs.items()).encode()
dst=out/'Time-Geometry-Research.zip'
with ZipFile(dst,'w',compression=ZIP_DEFLATED) as z:
    for k,v in docs.items():z.writestr(k,v)
with ZipFile(dst) as z:
    assert z.testzip() is None
    for k,v in docs.items():assert z.read(k)==v
    for line in z.read('sha256.txt').decode().splitlines():
        h,k=line.split('  ')
        assert hashlib.sha256(z.read(k)).hexdigest()==h
print(dst,len(docs),'files',dst.stat().st_size,'bytes; verified.')
