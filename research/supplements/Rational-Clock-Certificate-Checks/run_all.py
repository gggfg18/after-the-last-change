"""Check both four-state constructions and the scalar inequalities. Python 3.10+."""
from pathlib import Path
import subprocess
import sys

def main():
    root=Path(__file__).resolve().parent
    for name in ("three.py", "rational.py", "certify_spectrum.py"):
        print("====", name, "====", flush=True)
        subprocess.run([sys.executable, "-B", name], cwd=root, check=True)
    print("All arithmetic checks passed. For the analytic proof see original-proof.pdf and supplement.pdf.")

if __name__ == "__main__":
    main()
