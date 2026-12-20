"""Run checks, render offline lab and PDFs, package only named research files."""
from pathlib import Path
import os,sys,json,subprocess as sp
from zipfile import ZipFile,ZIP_DEFLATED
from hashlib import sha256
os.chdir(Path(__file__).resolve().parents[2])
src=Path('work/one-record')
for task,log in [('verify.py','checks.json'),('build.py','layout.txt'),('single_build.py','single-layout.txt')]:
    r=sp.run([sys.executable,'-u',str(src/task)],env={**os.environ,'PYTHONUTF8':'1'},
             stdout=sp.PIPE,stderr=sp.STDOUT)
    print(r.stdout.decode('utf8','replace')[-620:])
    r.check_returncode()
    if log.endswith('json'):json.loads(r.stdout)
    (src/log).write_bytes(r.stdout)
names='record.html direction.html resources.html gravity.html local.html meaning.html appendix.html precision.html style.css print.css demo.js second.js frequency.py dynamics.py verify.py build.py pack.py methods.md checks.json layout.txt README.txt single.py single_build.py single.html relational.html single.css single.js single-checks.json single-layout.txt'.split()
items={str((src/f).as_posix()):(src/f).read_bytes() for f in names}
for f in ('One-Record.pdf','One-Record.html','What-Remains.pdf','Only-One-Universe.pdf','Only-One-Universe.html'):
    items['outputs/'+f]=(Path('outputs')/f).read_bytes()
items['README.txt']=(src/'README.txt').read_bytes()
items['sha256.txt']=''.join(sha256(data).hexdigest()+'  '+name+'\n' for name,data in items.items()).encode()
bundle=Path('outputs/One-Record-Research.zip')
with ZipFile(bundle,'w',compression=ZIP_DEFLATED) as z:
    for name,data in items.items():z.writestr(name,data)
with ZipFile(bundle) as z:
    assert z.testzip() is None
    for name,data in items.items():assert data==z.read(name)
    for row in z.read('sha256.txt').decode().splitlines():
        checksum,name=row.split('  ')
        assert sha256(z.read(name)).hexdigest()==checksum
print(bundle,bundle.stat().st_size,'bytes.',len(items),'files verified.')
