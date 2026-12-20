"""Build and check the C99 kernel against independent Python integer updates."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import shutil
import subprocess
import sys

from certify import HERE, bounds, check, weights


def stream(seed):
    mask = (1 << 64) - 1
    while True:
        seed = (seed + 0x9e3779b97f4a7c15) & mask
        z = (seed ^ (seed >> 30)) * 0xbf58476d1ce4e5b9 & mask
        z = (z ^ (z >> 27)) * 0x94d049bb133111eb & mask
        yield (z ^ (z >> 31)) >> 32


def reference():
    w = weights(bounds())
    labels = stream(0x421a7ab93817fcd4)
    words = stream(0xb6e963d2d0345118)
    trace = []
    n_long = correct = 0
    for _ in range(16384):
        long = next(labels) >> 31
        n_long += long
        state = 0
        for _ in range(200 if long else 10):
            u = next(words)
            a, b, c = w[state]
            if u >= (1 << 32) - c:
                state = 2
            elif u >= a:
                state = 1
            else:
                state = 0
        trace.append("ABC"[state])
        correct += (state == 2) == long
    return "".join(trace), n_long, correct


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cc", help="one C99 compiler executable, e.g. gcc, clang, tcc")
    args = parser.parse_args()
    subprocess.run([sys.executable, "-B", str(HERE/"certify.py")], check=True)
    candidates = [args.cc] if args.cc else ["cc", "gcc", "clang", "tcc"]
    compiler = next((shutil.which(c) for c in candidates if shutil.which(c)), None)
    if compiler is None:
        parser.error("C99 compiler not found. Use --cc PATH or run certify.py separately.")
    compiler = str(Path(compiler).resolve())
    build = HERE/"_build"
    build.mkdir(exist_ok=True)
    program = build/("demo.exe" if os.name == "nt" else "demo")
    subprocess.run([compiler, "-Wall", "-std=c99", "-o", str(program),
                    "clock3.c", "demo.c"], cwd=HERE, check=True)
    result = subprocess.run([str(program)], cwd=build, check=True,
                            stdout=subprocess.PIPE, encoding="ascii")
    size, observed, summary = result.stdout.splitlines()
    print(size)
    trace, n_long, correct = reference()
    check(observed == trace, "C and Python terminal states differ")
    check(summary == f"trials={len(trace)} long={n_long} correct={correct}", "counts differ")
    print(summary, f"accuracy={correct/len(trace):.9f}")
    print("SHA-256 of ASCII terminal states, no newline:", sha256(trace.encode("ascii")).hexdigest())
    print("PASS: interface tests, 18 transition boundaries, and 16384 terminal states.")


if __name__ == "__main__":
    main()

