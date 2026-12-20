"""Offline check of four adjacent traces from the same TU Graz device.

Run python replicas.py next to replicas.json and A1.gz through A4.gz.
The A0 trace motivated this fixed rule. All four neighboring traces are
reported. Overlapping time pairs and eight within-trace blocks do not
constitute independent devices or independent repetitions.
"""
from pathlib import Path
import gzip
import hashlib
import json


ROOT = Path(__file__).resolve().parent
SHORT, LONG = 2, 400  # at 0.25 microseconds per step
NAMES = ("A1", "A2", "A3", "A4")


def score(bits):
    """With equal priors, guess short on a match and long on a mismatch."""
    n = len(bits) - LONG
    if n <= 0:
        raise ValueError("Too few observations for the fixed lags")
    y = bits[LONG:]
    short = sum(x == z for x, z in zip(bits[LONG - SHORT:-SHORT], y))
    long = sum(x == z for x, z in zip(bits[:-LONG], y))
    return (short + n - long) / (2 * n), short / n, long / n


def correlation(bits, d):
    """Use every valid pair for this lag and the mean of the full grid."""
    mu = 2 * sum(bits) / len(bits) - 1
    if abs(mu) == 1:
        return float("nan")
    equal = sum(x == y for x, y in zip(bits, bits[d:])) / (len(bits) - d)
    return (2 * equal - 1 - mu * mu) / (1 - mu * mu)


def analyze(bits):
    n = len(bits)
    total, ps, pl = score(bits)
    blocks = [score(bits[n*i//8:n*(i+1)//8])[0] for i in range(8)]
    c2, c4 = correlation(bits, 2), correlation(bits, 4)
    return dict(n=n, pairs_per_lag=n-LONG, p_same_short=ps, p_same_long=pl,
                score=total, blocks=blocks, mean_sign=2*sum(bits)/n-1,
                C2=c2, C4=c4, delta=c4-c2*c2)


def run():
    metadata = json.loads((ROOT / "replicas.json").read_text(encoding="utf-8"))
    results = {}
    print("Same device, fixed lags 0.5 and 100 us. Blocks are descriptive.")
    print("     N_grid  N_pairs   P_same_s   P_same_l      score         mu"
          "         C2         C4    C4-C2^2")
    for name in NAMES:
        entry = metadata["traces"][name]
        bits = gzip.decompress((ROOT / (name + ".gz")).read_bytes())
        if (len(bits) != entry["grid_n"] or not set(bits) <= {0, 1} or
                hashlib.sha256(bits).hexdigest() != entry["grid_sha256"]):
            raise ValueError(f"{name}: unexpected grid contents")
        r = results[name] = analyze(bits)
        keys = ("p_same_short", "p_same_long", "score", "mean_sign", "C2", "C4", "delta")
        print(f"{name} {r['n']:8d} {r['pairs_per_lag']:8d}" +
              "".join(f" {r[key]:10.7f}" for key in keys))
    print("Scores in eight chronological blocks, within-block pairs only")
    for name, r in results.items():
        print(name, " ".join(f"{x:.7f}" for x in r["blocks"]))
    return results


if __name__ == "__main__":
    run()
