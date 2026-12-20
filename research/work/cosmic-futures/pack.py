"""Recreate the results without external services; pack only declared outputs."""
import os,sys,json,subprocess as sp,hashlib
from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parents[2]
os.chdir(root)
p=Path('work/cosmic-futures');out=Path('outputs')
scripts=['data_fit.py','futures.py','growth.py','past_cone.py','audit.py','build.py']
logs=[]
for script in scripts:
   c=sp.run([sys.executable,'-u',str(p/script)],env={**os.environ,'PYTHONUTF8':'1'},stdout=sp.PIPE,stderr=sp.STDOUT)
   l=c.stdout.decode('utf8','replace')
   print(script,c.returncode, l if script=='build.py' or c.returncode else 'OK')
   c.check_returncode()
   logs.append(script+'\n'+l)
(p/'checks.txt').write_text('\n'.join(logs),'utf8')
names=scripts+['checks.txt','notes.md','history.html','measure.html','bounds.html','growth.html',
 'style.css','charts.js','fits.json','results.json','growth.json','independent.json',
 'pulse_check.json','predictions.csv','desi_mean.txt','desi_cov.txt',
 'sdss_DR12Consensus_final.dat','final_consensus_covtot_dM_Hz_fsig.txt','pack.py']
docs={f.as_posix():f.read_bytes() for f in [p/s for s in names]+[out/'Cosmic-Futures.html',out/'Cosmic-Futures.pdf']}
docs['README.txt']='先读 outputs/Cosmic-Futures.pdf 或离线交互版 outputs/Cosmic-Futures.html。\n复算步骤、参考文献与假设见 work/cosmic-futures/notes.md。\n逐项观测对照见 work/cosmic-futures/predictions.csv。\n'.encode()
docs['sha256.txt']=''.join(hashlib.sha256(v).hexdigest()+'  '+k+'\n' for k,v in docs.items()).encode()
dst=out/'Cosmic-Futures-Research.zip'
with ZipFile(dst,'w',compression=ZIP_DEFLATED) as z:
    for k,v in docs.items():z.writestr(k,v)
with ZipFile(dst) as z:
    assert z.testzip() is None
    for k,v in docs.items():assert z.read(k)==v
    for line in z.read('sha256.txt').decode().splitlines():
        h,k=line.split('  ')
        assert hashlib.sha256(z.read(k)).hexdigest()==h
print(dst,len(docs),'files',dst.stat().st_size,'bytes; verified.')
