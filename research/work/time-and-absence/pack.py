"""Build both notes and run all verifiers before packaging the local bundle."""
from pathlib import Path
import sys,subprocess as sp,os
from hashlib import sha256
from zipfile import ZipFile,ZIP_DEFLATED
root=Path(__file__).resolve().parents[2]
os.chdir(root)
primary=Path("work/time-and-absence")
extra=Path("work/stopping-family")
def execute(where,script,log):
    result=sp.run([sys.executable,'-u',str(where/script)],env={**os.environ,"PYTHONUTF8":"1"},capture_output=True)
    print(result.stdout.decode('utf-8','replace'))
    if result.returncode:
        print(result.stderr.decode('utf-8','replace'))
        result.check_returncode()
    (where/log).write_bytes(result.stdout)
for where,task,log in [(primary,"verify.py","algebra.txt"),(primary,"readout.py","readout.txt"),
                       (extra,"verify.py","checks.txt"),(primary,"build.py","layout.txt"),(extra,"build.py","layout.txt")]:
    execute(where,task,log)
A=['start.html','fluid.html','stability.html','quantum.html','past.html','microscopic.html','verify.py','readout.py','pack.py','algebra.txt','readout.txt','frontier.md']
B=['theorem.html','upper.html','verify.py','checks.txt']
common=['build.py','style.css','demo.js','print.css','layout.txt']
files=[primary/p for p in A+common]+[extra/p for p in B+common]+[Path("outputs")/(name+ext) for name in ("Time-and-Absence","Stopping-Family") for ext in ('.html','.pdf')]+[primary/"README.txt"]
files=list(dict.fromkeys(files))
bundle=Path("outputs/Time-and-Absence-Research.zip")
with ZipFile(bundle,'w',compression=ZIP_DEFLATED) as z:
    for f in files:z.write(f)
    z.write(primary/"README.txt","README.txt")
    z.writestr("sha256.txt",'\n'.join(sha256(f.read_bytes()).hexdigest()+"  "+f.as_posix() for f in files)+'\n')
with ZipFile(bundle) as z:
    assert z.testzip() is None
    for f in files:assert z.read(f.as_posix())==f.read_bytes()
    print(len(z.namelist()),'files in verified archive')
print(bundle,bundle.stat().st_size)
