"""Post-hoc calibration illustration. Reads the existing simulated data only."""
import csv
import hashlib
import io
import json
from pathlib import Path


DATA = Path(__file__).resolve().parents[1] / "bench" / "series01" / "trials.csv"
SHA256 = "44157a7043cc6d74e4206389b6f94b87d2486e40901b83ed6644244e96e3a391"
STATES = "ABC"
SHORT, LONG = "short", "long"
SPLIT = 2048
SCALE = 10000


def load():
    raw = DATA.read_bytes().replace(b"\r\n", b"\n")
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError("This illustration requires the original series01 CSV.")
    rows = list(csv.DictReader(io.StringIO(raw.decode("ascii"))))
    if len(rows) != 2*SPLIT or any(
        r["trial_id"] != str(i) or r["source"] != "emulated" or
        r["state"] not in tuple(STATES) or r["target"] not in (SHORT, LONG)
        for i, r in enumerate(rows, 1)
    ):
        raise ValueError("Unexpected row order, source, label, or state.")
    return rows


def counts(rows):
    return {s: {t: sum(r["state"] == s and r["target"] == t for r in rows)
                for t in (SHORT, LONG)} for s in STATES}


def fit(calibration):
    # Each state votes for its majority label. Ties (including no data) -> short.
    return {s: LONG if c[LONG] > c[SHORT] else SHORT
            for s, c in counts(calibration).items()}


def predict(rule, states):
    return [rule[s] for s in states]


def hits(pred, labels):
    return sum(x == y for x,y in zip(pred, labels, strict=True))


def safe_grid_point(k, n, j):
    """Check 8*exp[-n D(k/n || j/SCALE)] <= .05 by integer arithmetic."""
    return (0 <= j*n < k*SCALE
            and 160*(n*j)**k*(n*(SCALE-j))**(n-k)
            <= (SCALE*k)**k*(SCALE*(n-k))**(n-k))


def lower_count(k, n):
    """Conservative lower endpoint, in units of 1/10000."""
    if not 0 <= k <= n or n <= 0:
        raise ValueError("Count outside sample")
    lo, hi = 0, SCALE+1
    while hi-lo > 1:
        mid = (hi+lo)//2
        if safe_grid_point(k, n, mid):
            lo = mid
        else:
            hi = mid
    return lo


def align(pred, n_long, joint_long):
    """Construct a synthetic matching, preserving both empirical margins."""
    pools = {t: [i for i, val in enumerate(pred) if val == t] for t in (SHORT, LONG)}
    if not (0 <= joint_long <= len(pools[LONG])
            and 0 <= n_long-joint_long <= len(pools[SHORT])):
        raise ValueError("Impossible overlap")
    y = [SHORT]*len(pred)
    for i in pools[LONG][:joint_long]+pools[SHORT][:n_long-joint_long]:
        y[i] = LONG
    return y


def report():
    rows = load()
    train, holdout = rows[:SPLIT], rows[SPLIT:]
    rule = fit(train)
    states = [r["state"] for r in holdout]
    predictions = predict(rule, states)
    # From this line on, unblind. No calls to fit on holdout records.
    labels = [r["target"] for r in holdout]
    k, n = hits(predictions, labels), len(labels)
    lo, hi = lower_count(k, n), SCALE-lower_count(n-k, n)
    def flip(y):
        return LONG if y == SHORT else SHORT
    both_swapped = predict(fit([{**r, "target":flip(r["target"])} for r in train]), states)
    opposite = list(map(flip, labels))
    swaps = {}
    for x, y in ("AB", "AC", "BC"):
        changed = [{x:y, y:x}.get(s, s) for s in states]
        swaps[x+y] = hits(predict(rule, changed), labels)
    # Forbidden timestamp diagnostic only. This function never trains on it.
    leaky = [LONG if float(r["elapsed_s"]) >= 1 else SHORT for r in holdout]
    matched = {str(j): hits(predictions, align(predictions, labels.count(LONG), j))
               for j in (0, 486, 950, 998)}
    return dict(kind="posthoc_emulated_only", sha256_lf=SHA256,
                calibration_n=len(train), validation_n=n, rule=rule,
                calibration=counts(train), validation=counts(holdout),
                validation_correct=k, accuracy=k/n,
                conditional_simultaneous_interval=[lo/SCALE, hi/SCALE],
                swapped_validation_labels_correct=hits(predictions, opposite),
                swapped_both_labels_correct=hits(both_swapped, opposite),
                forbidden_timestamp_only_correct=hits(leaky,labels),
                swapped_state_codes_correct=swaps,
                synthetic_correct_by_joint_long_count=matched,
                adversarial_changes_to_empirical_chance=k-n//2,
                strict_chance_margin_basis_points=lo-SCALE//2)


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, sort_keys=True))
