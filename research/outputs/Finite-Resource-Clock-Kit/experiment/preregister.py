"""Freeze a fixed-sample protocol before data collection. Python 3.10+."""
import argparse
import hashlib
import json
import re
from datetime import datetime, timezone
from decimal import Decimal as D
from pathlib import Path

VERSION = "final-state-v1"
FIELDS = ["trial_id", "source", "target", "elapsed_s", "state", "prediction"]
LABELS = ("short", "long")
SOURCES = ("real", "emulated", "simulated")
MAX_N = 1_000_000
ALPHA = D("0.025")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def seconds(value):
    require(type(value) is str and re.fullmatch(r"(?:0|[1-9][0-9]{0,3})(?:\.[0-9]{1,18})?", value),
            "time must be plain decimal seconds (up to 18 fractional digits)")
    require(D(value) > 0, "time must be positive")
    return D(value)


def design(n, source, short_window, long_window, short_states=("A", "B"), long_states=("C",)):
    require(type(n) is int and 1 <= n <= MAX_N, f"n must be 1..{MAX_N}")
    require(source in SOURCES, "invalid source")
    for pair in (short_window, long_window):
        require(isinstance(pair, (list, tuple)) and len(pair) == 2, "two endpoints per window required")
    a, b, c, d = map(seconds, (*short_window, *long_window))
    require(a <= D("0.1") <= b < c <= D("2") <= d,
            "ordered, disjoint windows must include 0.1 and 2 seconds")
    for group in (short_states, long_states):
        require(isinstance(group, (list, tuple)) and 0 < len(group) <= 256, "invalid state mapping")
        for name in group:
            require(type(name) is str and re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]{0,47}", name),
                    "invalid state name")
    require(len(set(short_states) | set(long_states)) == len(short_states) + len(long_states),
            "state names must be unique")
    return {
        "schema": VERSION, "n": n, "source": source,
        "windows_s": {"short": list(short_window), "long": list(long_window)},
        "states": {"short": list(short_states), "long": list(long_states)},
        "csv_fields": FIELDS,
        "assignment": "Independent fair label per trial, hidden from clock and classifier",
        "sampling": "Independent restarts. No label-dependent preparation or state-dependent timing.",
        "batch_rule": "Shared snapshot times require both candidate times fixed independently of paths and labels. Conditional on those times all paths and labels are independent.",
        "source_definition": {"real": "Physical clock observation", "emulated": "Wall-clock timed software Markov simulation, not a hardware energy measurement", "simulated": "Synthetic software data"}[source],
        "measurement": "One terminal state. No timestamps, label or trajectory for prediction.",
        "stopping": "Exactly n consecutive trials. No interim decision, retries, replacement or deletion.",
        "invalid": "Reject the entire confirmatory analysis on any invalid row or window violation.",
        "family": "Bonferroni: two one-sided binomial tests, family alpha 0.05",
        "nulls": ["two_state_window_upper_bound", "0.91"],
        "alpha_each": str(ALPHA),
    }


def encode(obj):
    return (json.dumps(obj, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False) + "\n").encode()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def save(path, data):
    with Path(path).open("xb") as stream:
        stream.write(data)


def load_plan(path):
    raw = Path(path).read_bytes()
    require(len(raw) < 128_000, "plan too large")
    try:
        p = json.loads(raw)
        rebuilt = design(p["n"], p["source"], p["windows_s"]["short"], p["windows_s"]["long"],
                         p["states"]["short"], p["states"]["long"])
        dt = datetime.fromisoformat(p["created_utc"])
        require(dt.tzinfo == timezone.utc, "plan must have a UTC timestamp")
        rebuilt["created_utc"] = p["created_utc"]
        require(encode(rebuilt) == raw, "plan is noncanonical or altered")
    except (KeyError, TypeError, ValueError, RecursionError) as exc:
        raise ValueError(f"invalid plan: {exc}") from exc
    return rebuilt, digest(raw)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True)
    parser.add_argument("--source", required=True, choices=SOURCES)
    parser.add_argument("--n", type=int, required=True)
    parser.add_argument("--short-window", nargs=2, default=["0.1", "0.1"], metavar=("MIN", "MAX"))
    parser.add_argument("--long-window", nargs=2, default=["2", "2"], metavar=("MIN", "MAX"))
    parser.add_argument("--short-states", nargs="+", default=["A", "B"])
    parser.add_argument("--long-states", nargs="+", default=["C"])
    args = parser.parse_args()
    try:
        plan = design(args.n, args.source, args.short_window, args.long_window,
                      args.short_states, args.long_states)
        plan["created_utc"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
        data = encode(plan)
        save(args.out, data)
        print("PLAN SHA256", digest(data))
        print("Record this hash independently before the first trial.")
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()

