"""Fit T(z) = T0 * (1 + z)**(1 - beta) to 18 published Planck tSZ bins.

Hurier et al. (2014), A&A 561, A143, Tables 3 and 4, sections 6.3 and 7.
https://www.aanda.org/articles/aa/pdf/2014/01/aa22632-13.pdf#page=6
https://www.aanda.org/articles/aa/pdf/2014/01/aa22632-13.pdf#page=8

Run with Python 3 and the adjacent hurier2014.csv. Each nonempty bin gives
the cluster count n, Y500-weighted redshift z, temperature T and statistical
and systematic uncertainties stat and sys (all three in K). The quoted
errors already describe each bin, so n gives no additional weight.

This is a Gaussian fit to rounded summary data with T0 fixed. The original
map analysis and the uncertainty on T0 are outside its scope.
"""

import csv
from math import fsum, isfinite
from pathlib import Path

T0 = 2.726  # K, fixed reference in both fits


def read_bins():
    with Path(__file__).with_name("hurier2014.csv").open(encoding="utf-8") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != ["n", "z", "T", "stat", "sys"]:
            raise ValueError("Unexpected CSV columns")
        rows = [(int(r["n"]), float(r["z"]), float(r["T"]),
                 float(r["stat"]), float(r["sys"])) for r in reader]
    if len(rows) != 18 or sum(r[0] for r in rows) != 813:
        raise ValueError("Expected 18 bins covering 813 clusters")
    if not all(isfinite(x) and x > 0 for row in rows for x in row):
        raise ValueError("All entries must be finite and positive")
    if any(a[1] >= b[1] for a, b in zip(rows, rows[1:])):
        raise ValueError("Effective redshifts must be strictly increasing")
    return rows


def chi2(beta, rows, correlated):
    # With a common bandpass offset, C = diag(stat**2) + sys * sys^T.
    # Apply its inverse via the rank-one Sherman-Morrison formula.
    squares = []
    projection = []
    norm = []
    for _, z, temp, stat, sys in rows:
        residual = (temp - T0 * (1 + z)**(1 - beta)) / stat
        squares.append(residual**2)
        if correlated:
            projection.append(residual * sys / stat)
            norm.append((sys / stat)**2)
    return fsum(squares) - fsum(projection)**2 / (1 + fsum(norm))


def minimum(cost):
    # Ternary search over a broad bracket around adiabatic evolution.
    lo, hi = -1.0, 1.0
    for _ in range(65):
        a, b = (2 * lo + hi) / 3, (lo + 2 * hi) / 3
        if cost(a) < cost(b):
            hi = b
        else:
            lo = a
    return (lo + hi) / 2


def crossing(cost, best, outside):
    """Locate a delta-chi-square = 1 crossing on either side of best."""
    target = cost(best) + 1
    if cost(outside) <= target:
        raise ValueError("Increase the search bracket")
    inside = best
    for _ in range(48):
        mid = (inside + outside) / 2
        if cost(mid) < target:
            inside = mid
        else:
            outside = mid
    return (inside + outside) / 2


def report(rows, correlated):
    def cost(beta):
        return chi2(beta, rows, correlated)

    best = minimum(cost)
    low = crossing(cost, best, -1)
    high = crossing(cost, best, 1)
    print("Statistical + fully correlated bandpass" if correlated
          else "Statistical weights only")
    print(f"  beta = {best:.6f}, delta chi2 = 1 interval [{low:.6f}, {high:.6f}]")
    print(f"  chi2_min = {cost(best):.6f} (17 dof), chi2(0) = {cost(0):.6f} (18 dof)")

    # The range measures sensitivity to omitting individual bins.
    omitted = []
    for i, row in enumerate(rows):
        subset = rows[:i] + rows[i + 1:]
        value = minimum(lambda beta: chi2(beta, subset, correlated))
        omitted.append((value, row[1]))
    for label, (value, z) in [("min", min(omitted)), ("max", max(omitted))]:
        print(f"  leave-one-bin-out {label} beta = {value:.6f} (omit z = {z:.3f})")


if __name__ == "__main__":
    data = read_bins()
    print(f"{len(data)} bins, {sum(r[0] for r in data)} clusters, fixed T0 = {T0} K")
    report(data, correlated=False)
    report(data, correlated=True)
