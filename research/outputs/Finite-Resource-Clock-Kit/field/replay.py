"""Offline replay by default. With --fetch, verify 18 small CSVs and rebuild the extract."""
import csv
import hashlib
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction as Q
from pathlib import Path
from urllib.parse import quote
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
SOURCE = json.loads((HERE / "sources.json").read_text(encoding="utf-8"))
EXTRACT = HERE / "readings.csv"
COLS = ("brand", "dut", "typ", "klass", "rated_V", "current_A", "peak_s", "t_short_s", "short_V",
        "t_long_s", "long_V", "rows", "sha256")
BRANDS = ["Eaton", "Kyocera", "Maxwell", "Sech", "Vishay", "WürthElektronik"]


def require(ok, diagnosis):
    if not ok:
        raise ValueError(diagnosis)


def read_one(entry):
    path = entry["path"]
    brand = path.split("/")[1]
    dut = path.split("_DUT")[1][0]
    require(0 < entry["size"] < 700000, path)
    refs = (SOURCE["commit"], "1.0", SOURCE["commit"], "1.0")
    for attempt, ref in enumerate(refs):
        url = "https://raw.githubusercontent.com/{}/{}/{}".format(
            SOURCE["repo"], ref, quote(path))
        try:
            with urlopen(url, timeout=8+attempt*4) as response:
                raw = response.read(entry["size"]+1)
            break
        except OSError:
            if attempt == len(refs)-1:
                raise
    require(len(raw) == entry["size"], path)
    blob = b"blob %d\0" % len(raw) + raw
    require(hashlib.sha1(blob).hexdigest() == entry["sha"], "Git mismatch " + path)
    rows = [r for r in csv.reader(raw.decode("utf-8-sig").splitlines()) if r]
    i = rows.index(["time", "value", "derivative"])
    meta = {r[0]: r[1] for r in rows[:i]}
    # The three Würth files named C_A4 have typ=ESR, klass=3 in the source.
    wurth = brand == BRANDS[-1]
    require(meta["dut"] == dut and Q(meta["capacitance"]) == 25 and
            meta["klass"] == ("3" if wurth else "4") and
            Q(meta["I_dc"]) == Q(meta["U_R"]) == (Q("2.7") if wurth else 3), path)
    samples = rows[i+1:]
    start = Q(meta["peak_time"])
    require(abs(Q(samples[0][0])-start) <= Q("1e-8"), "origin " + path)
    out = [brand, dut, meta["typ"], meta["klass"], meta["U_R"], meta["I_dc"], meta["peak_time"]]
    # Select only a measured row at each elapsed time. Never interpolate.
    for delay in (Q("0.1"), Q(2)):
        match = [r for r in samples if abs(Q(r[0])-start-delay) <= Q("1e-8")]
        require(len(match) == 1, "missing or ambiguous observation " + path)
        out.extend(match[0][:2])
    out += [str(len(samples)), hashlib.sha256(raw).hexdigest()]
    return dict(zip(COLS, out))


def extract():
    entries = SOURCE["files"]
    require(len(entries) == 18 and sum(e["size"] for e in entries) < 5000000,
            "unexpected source list")
    with ThreadPoolExecutor(max_workers=4) as pool:
        records = list(pool.map(read_one, entries))
    if EXTRACT.exists():
        with EXTRACT.open(encoding="utf-8", newline="") as f:
            require(list(csv.DictReader(f)) == records, "extract differs from source")
    else:
        with EXTRACT.open("x", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=COLS)
            writer.writeheader()
            writer.writerows(records)


def replay(rows, normalized):
    def score(voltage, rating):
        return Q(voltage)/Q(rating) if normalized else Q(voltage)

    calibration = [r for r in rows if r["dut"] == "1"]
    keep = [r for r in rows if r["dut"] != "1"]
    threshold = sum(score(r[k+"_V"], r["rated_V"])
                    for r in calibration for k in ("short", "long"))/(2*len(calibration))
    def classify(voltage, rating):
        return "long" if score(voltage, rating) < threshold else "short"

    print("V/rated" if normalized else "volts", "threshold", str(threshold),
          "approx", round(float(threshold), 9))
    selected = []
    margins = []
    for r in keep:
        # Alternate which validation device gets the short time, by brand.
        assigned_short = str(2 + BRANDS.index(r["brand"]) % 2)
        label = "short" if r["dut"] == assigned_short else "long"
        voltage, rating = r[label+"_V"], r["rated_V"]
        pred = classify(voltage, rating)
        selected.append((label, pred == label))
        margins.append((1 if label == "short" else -1)*(score(voltage, rating)-threshold))
        print(r["brand"], r["dut"], label, voltage, "=>", pred)
    print("one per device", sum(hit for k, hit in selected), "/", len(selected),
          "short", sum(hit for k, hit in selected if k == "short"),
          "long", sum(hit for k, hit in selected if k == "long"))
    print("smallest signed margin", round(float(min(margins)), 9))
    # Secondary check only. These are paired data, not new independent trials.
    paired = [classify(r[k+"_V"], r["rated_V"]) == k
              for r in keep for k in ("short", "long")]
    print("paired endpoints", sum(paired), "/", len(paired))


if __name__ == "__main__":
    if sys.argv[1:] == ["--fetch"]:
        extract()
    elif sys.argv[1:]:
        raise SystemExit("Usage: python replay.py [--fetch]")
    with EXTRACT.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    require(sorted((r["brand"], r["dut"]) for r in rows) ==
            sorted((brand, str(k)) for brand in BRANDS for k in (1, 2, 3)),
            "unexpected device set")
    for r in rows:
        for name, delay in (("short", Q(".1")), ("long", Q(2))):
            require(abs(Q(r["t_"+name+"_s"])-Q(r["peak_s"])-delay) <= Q("1e-8"),
                    "elapsed time")
    replay(rows, True)
    replay(rows, False)
    print("Sensitivity: only devices with typ=C and klass=4 in the header")
    replay([r for r in rows if r["typ"] == "C" and r["klass"] == "4"], True)
