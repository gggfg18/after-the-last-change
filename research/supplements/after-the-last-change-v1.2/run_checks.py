"""Run the local draft's deterministic and seeded checks, without network access."""
from pathlib import Path
import subprocess
import sys
import os
root=Path(__file__).resolve().parent
def run(p, *args):
    command=[sys.executable,'-B',*args]
    print('\n[{}] {}'.format(p,' '.join(command[1:])),flush=True)
    subprocess.run(command,cwd=root/p,env={**os.environ,'PYTHONUTF8':'1'},check=True)
if __name__=="__main__":
    run('.', '-m','unittest','-v','test_reproduce')
    run('checks/sky','verify.py')
    for script in ['check_basics.py','check_bound.py','check_relax.py','timing_data.py','compare.py']:
        run('checks/records',script)
    run('checks/records/replicas','replicas.py')
    print('All offline checks completed.')
