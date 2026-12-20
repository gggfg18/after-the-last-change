"""Optional verification against the public TU Graz ZIP (requires requests).

Run python -B get_replicas.py. This uses only a 21 MB HTTP byte range.
The original CSV bytes and ZIP prefix remain in memory. Bundled results
are checked against the reconstructed binary grids without overwriting them.
"""
from bisect import bisect_left
import gzip
import hashlib
import json
from math import floor
from statistics import median
import struct
import zlib

from replicas import NAMES, ROOT


URL = "https://repository.tugraz.at/api/records/92dkj-78y77/files/CHIP4_0_0Mrad.zip/content"
FOLDER = "0_0Mrad/ARRAY4/RTN/VDD 600/0/"
LIMIT = 21_000_000
DT = 0.25e-6


def fetch_prefix():
    import requests
    headers = {"Range": f"bytes=0-{LIMIT-1}", "Accept-Encoding": "identity"}
    with requests.get(URL, headers=headers, stream=True, timeout=(30, 180)) as resp:
        resp.raise_for_status()
        if (resp.status_code != 206 or not resp.headers.get("Content-Range", "")
                .startswith(f"bytes 0-{LIMIT-1}/")):
            raise ValueError("Server did not return the requested byte range")
        prefix = resp.raw.read(LIMIT)
        if len(prefix) != LIMIT:
            raise ValueError("Truncated response")
        return prefix


def members(prefix):
    wanted = {FOLDER + name + ".Wfm.csv": name for name in NAMES}
    pos = 0
    while wanted and pos + 30 <= len(prefix):
        fields = struct.unpack_from("<IHHHHHIIIHH", prefix, pos)
        sig, _, flags, method, _, _, crc, packed, size, n, extra = fields
        if sig != 0x04034B50 or flags & 9:
            raise ValueError("Unsupported ZIP local header")
        filename = prefix[pos + 30:pos + 30 + n].decode()
        start = pos + 30 + n + extra
        pos = start + packed
        if filename not in wanted:
            continue
        name = wanted.pop(filename)
        if method != 8 or pos > len(prefix) or size > 20_000_000:
            raise ValueError("Unexpected compression or member size")
        raw = zlib.decompress(prefix[start:pos], -15)
        if len(raw) != size or zlib.crc32(raw) != crc:
            raise ValueError(f"CRC or length mismatch for {name}")
        entry = dict(member=filename, source_bytes=size, source_crc32=f"{crc:08x}",
                     source_sha256=hashlib.sha256(raw).hexdigest(),
                     compressed_start=start, compressed_end_inclusive=pos-1)
        yield name, raw, entry
    if wanted:
        raise ValueError(f"Missing members: {list(wanted)}")


def prepare(raw):
    times, values = [], []
    for line in raw.decode("utf-8-sig").splitlines():
        t, value = map(float, line.strip().replace(",", ".").split(";")[:2])
        times.append(t)
        values.append(value)
    n = len(times)
    k = n // 4
    threshold = median(values[:k])
    gaps = [b - a for a, b in zip(times, times[1:])]
    if min(gaps) <= 0:
        raise ValueError("Unordered timestamps")
    grid = bytearray()
    worst = 0.0
    for i in range(1, floor((times[-1] - times[k]) / DT) + 1):
        target = times[k] + i * DT
        right = bisect_left(times, target, lo=k)
        j = min(range(max(k, right - 1), min(n, right + 1)),
                key=lambda idx: abs(times[idx] - target))
        grid.append(values[j] > threshold)
        worst = max(worst, abs(times[j] - target))
    entry = dict(n=n, k=k, threshold=threshold, t0_s=times[0], tk_s=times[k],
                 t_last_s=times[-1], gap_min_s=min(gaps), gap_max_s=max(gaps),
                 grid_n=len(grid), worst_abs_error_s=worst,
                 grid_sha256=hashlib.sha256(grid).hexdigest())
    return bytes(grid), entry


def verify():
    expected = json.loads((ROOT / "replicas.json").read_text(encoding="utf-8"))
    for name, raw, entry in members(fetch_prefix()):
        grid, timing = prepare(raw)
        entry.update(timing)
        if entry != expected["traces"][name]:
            raise ValueError(f"{name}: metadata mismatch")
        if gzip.decompress((ROOT / (name + ".gz")).read_bytes()) != grid:
            raise ValueError(f"{name}: binary data mismatch")
        print(name, "ZIP CRC, source SHA-256, timing and binary grid verified")


if __name__ == "__main__":
    verify()
