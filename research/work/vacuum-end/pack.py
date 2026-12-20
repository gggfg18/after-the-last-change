"""Recreate the results without external services; pack only declared outputs."""
import os,sys,json,subprocess as sp,hashlib
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parents[2]
os.chdir(root)
p=Path('work/vacuum-end');out=Path('outputs')
scripts=['readers.py','paircheck.py','audit.py','dates.py','build.py']
logs=[]
for script in scripts:
   c=sp.run([sys.executable,'-W','error','-u',str(p/script)],env={**os.environ,'PYTHONUTF8':'1'},stdout=sp.PIPE,stderr=sp.STDOUT)
   l=c.stdout.decode('utf8','replace')
   print(script,c.returncode, l if script=='build.py' or c.returncode else 'OK')
   c.check_returncode()
   logs.append(script+'\n'+l)
(p/'checks.txt').write_text('\n'.join(logs),'utf8')
names=scripts+['begin.html','matter.html','field.html','readout.html','return.html','extra.html','age.html','style.css','charts.js','notes.md','checks.txt','windows.json','extra.json','pack.py']
docs={f.as_posix():f.read_bytes() for f in [p/s for s in names]+[out/'Vacuum-End.html',out/'Vacuum-End.pdf',out/'Vacuum-Core.pdf']}
docs['README.txt']='先读 outputs/Vacuum-Core.pdf。摘录保留原页码。完整证明与互动图见 outputs/Vacuum-End.pdf 和 outputs/Vacuum-End.html。复算步骤和误差说明见 work/vacuum-end/notes.md。'.encode()
docs['sha256.txt']=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in docs.items()).encode()
dst=out/'Vacuum-End-Research.zip'
with ZipFile(dst,'w',compression=ZIP_DEFLATED) as z:
    for k,v in docs.items():z.writestr(k,v)
with ZipFile(dst) as z:
    assert z.testzip() is None
    for k,v in docs.items():assert z.read(k)==v
    for line in z.read('sha256.txt').decode().splitlines():
        h,k=line.split('  ')
        assert hashlib.sha256(z.read(k)).hexdigest()==h
print(dst,len(docs),'files',dst.stat().st_size,'bytes; verified.')
