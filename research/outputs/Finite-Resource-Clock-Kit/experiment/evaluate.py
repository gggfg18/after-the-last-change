"""Read one locked plan and an independent final-state CSV. Never changes the input."""
import argparse
import csv
import io
import json
from decimal import Decimal as D
from pathlib import Path
from binomial import nulls, test_record
from preregister import FIELDS, LABELS, digest, encode, load_plan, require, save, seconds


def evaluate(plan_path, csv_path, pinned_digest=None):
    plan, sha = load_plan(plan_path)
    if pinned_digest is not None:
        require(sha == pinned_digest.lower(), "locked plan SHA-256 mismatch")
    n = plan["n"]
    path = Path(csv_path)
    require(path.stat().st_size <= 512*(n+1), "oversized input for this plan")
    raw = path.read_bytes()
    require(b"\0" not in raw, "NUL byte in CSV")
    reader = csv.reader(io.StringIO(raw.decode("utf-8-sig"), newline=""), strict=True)
    require(next(reader, None) == FIELDS, "unexpected header; expected " + ",".join(FIELDS))
    states = {s: label for label, group in plan["states"].items() for s in group}
    count = {s: 0 for s in states}
    labels = {label: dict(n=0, correct=0, min_elapsed_s=None, max_elapsed_s=None) for label in LABELS}
    windows = {label: tuple(map(seconds, pair)) for label, pair in plan["windows_s"].items()}
    seen = 0
    for seen, row in enumerate(reader, 1):
        where = f"trial {seen}: "
        require(seen <= n and len(row) == len(FIELDS), where + "extra trial or incorrect field count")
        tid, source, truth, elapsed, state, pred = row
        require(tid == str(seen), where + "ids must be consecutive starting at 1")
        require(source == plan["source"], where + "source conflicts with plan")
        require(truth in LABELS and pred in LABELS, where + "invalid target or prediction")
        require(state in states and pred == states[state], where + "state or decision conflicts with plan")
        t = seconds(elapsed)
        a, b = windows[truth]
        require(a <= t <= b, where + "elapsed outside plan; no dropping or replacement")
        count[state] += 1
        entry = labels[truth]
        entry["n"] += 1
        entry["correct"] += int(truth == pred)
        for op, key in [(min, "min_elapsed_s"), (max, "max_elapsed_s")]:
            entry[key] = str(op(t, D(entry[key] or elapsed)))
    require(seen == n, f"wrong number of trials: {seen}, expected {n}")
    correct = sum(x["correct"] for x in labels.values())
    tests = {key: test_record(n, correct, p) for key, p in nulls(plan).items()}
    return {
        "schema": plan["schema"], "n": n, "source": plan["source"],
        "source_definition": plan["source_definition"],
        "plan_sha256": sha, "external_hash_checked": pinned_digest is not None,
        "csv_sha256": digest(raw), "correct": correct, "accuracy": str(D(correct)/n),
        "by_label": labels, "state_counts": count, "windows_s": plan["windows_s"],
        "family": plan["family"], "tests": tests,
        "tail_semantics": "Enclosures of P(Bin(n,null_upper)>=correct). Use p_upper for decisions.",
        "caveats": [
            "Data provenance, prior registration, label fairness and blinding require an external audit.",
            plan["batch_rule"],
            "The 0.91 null is for iid trials, or conditional success <=0.91 per trial given prior history and shared schedule.",
            "A rejection concerns the tested model under its assumptions, not a unique number of internal states.",
            "No energy consumption, free energy threshold or cosmological conclusion is inferred."
        ]
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", required=True)
    parser.add_argument("--plan-sha256")
    parser.add_argument("--csv", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args()
    try:
        report = evaluate(args.plan, args.csv, args.plan_sha256)
        save(args.out, encode(report))
    except (OSError, ValueError, csv.Error, ArithmeticError) as exc:
        parser.error(f"no inference: {exc}")
    print(json.dumps(report, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()

