"""Independent seeded streams for labels, schedule and Markov paths. Synthetic trials only."""
import argparse
import csv
from decimal import Decimal as D
from fractions import Fraction
import hashlib
import io
from pathlib import Path
import random
from preregister import FIELDS, digest, load_plan, require, save


def stream(seed, domain):
    # Explicit domain separation avoids accidental reuse of a single
    # uniform draw as both the hidden label and the Markov transition.
    source = f"single-read/v1/{domain}/{seed}".encode()
    return random.Random(int.from_bytes(hashlib.sha256(source).digest(), "big"))


def sample_time(bounds, rng):
    # Uniform grid in integer attoseconds, within the prespecified window.
    lo, hi = [int(Fraction(x)*10**18) for x in bounds]
    return D(rng.randrange(lo, hi+1)).scaleb(-18)


def path(t_short, t_long, rng, clock="original"):
    # Sample a single CTMC trajectory for both potential snapshots,
    # before consulting the trial's hidden label.
    t, state = 0.0, "A"
    snapshots = []
    if clock == "robust":
        rates = {"A": 3.0, "B": 4.5, "C": 0.1}
        toward_a = 1/9
    else:
        rates = {"A": 3.0, "B": 10.0, "C": 0.25}
        toward_a = 0.3
    times = [float(t_short), float(t_long)]
    while len(snapshots) < 2:
        event = t + rng.expovariate(rates[state])
        while len(snapshots) < 2 and event > times[len(snapshots)]:
            snapshots.append(state)
        if len(snapshots) == 2:
            break
        state = ("A" if rng.random() < toward_a else "C") if state == "B" else "B"
        t = event
    return snapshots


def classify(state):
    return "long" if state == "C" else "short"


def generate(plan, seed, clock="original"):
    require(clock in ("original", "robust"), "unknown clock")
    require(plan["source"] == "simulated", "simulator only accepts simulated plans")
    require(plan["states"] == {"short": ["A", "B"], "long": ["C"]},
            "simulator requires A and B short, C long")
    require(type(seed) is int and 0 <= seed < 2**128, "seed must be a nonnegative 128-bit integer")
    labels, timing, dynamics = (stream(seed, x) for x in ("label", "time", "path"))
    out = io.StringIO(newline="")
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(FIELDS)
    for i in range(1, plan["n"]+1):
        times = [sample_time(plan["windows_s"][x], timing) for x in ("short", "long")]
        states = path(*times, dynamics, clock)
        index = labels.getrandbits(1)
        state = states[index]
        prediction = classify(state)
        truth = ("short", "long")[index]
        writer.writerow((i, "simulated", truth, format(times[index], "f"), state, prediction))
    return out.getvalue().encode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", required=True)
    parser.add_argument("--seed", type=int, required=True)
    parser.add_argument("--out", required=True)
    parser.add_argument("--clock", choices=("original", "robust"), default="original")
    args = parser.parse_args()
    try:
        plan, sha = load_plan(args.plan)
        data = generate(plan, args.seed, args.clock)
        save(Path(args.out), data)
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    print(f"SIMULATED ONLY | seed={args.seed} | clock={args.clock} | plan={sha} | csv={digest(data)}")


if __name__ == "__main__":
    main()

