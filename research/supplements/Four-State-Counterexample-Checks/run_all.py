"""Run all checks in a fresh interpreter, with no third-party packages."""
import subprocess
import sys
from pathlib import Path

root = Path(__file__).resolve().parent
for name in ('constants.py', 'verify4.py', 'independent.py'):
    print('=== '+name+' ===',flush=True)
    subprocess.run([sys.executable,'-B',str(root/name)],cwd=root,check=True)
print('All computational checks passed. The analytic inequalities still require mathematical review.')
