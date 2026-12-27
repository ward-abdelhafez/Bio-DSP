#!/usr/bin/env python3
"""Score the ECG detector against the MIT-BIH Arrhythmia Database (PhysioNet).

Records are downloaded on first use, checked against tests/mitdb_sha256.txt and
cached. They are not redistributed here (ODC-By 1.0; Moody & Mark 2001,
Goldberger et al. 2000).

Scoring: first signal of each record, one-to-one matching within +/-150 ms, first
2.5 s skipped (learning), ventricular flutter segments ("[" to "]") excluded.
"""

from __future__ import annotations

import argparse
import hashlib
import subprocess
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

URL = "https://physionet.org/files/mitdb/1.0.0/"
HASHES = Path(__file__).with_name("mitdb_sha256.txt")
FS = 360
MATCH = int(0.150 * FS)
SKIP = int(2.5 * FS)
# Difficult records (noise, tall T, PVCs, pauses, flutter) plus one clean one.
SUBSET = ["100", "105", "108", "114", "118", "203", "207", "217", "222", "232"]
# WFDB annotation codes that mark a beat: N L R a V F J A S E j / Q e n f r ...
BEAT_CODES = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 25, 30, 34, 35, 38, 41}
VF_ON, VF_OFF = 32, 33


def load_hashes() -> dict[str, str]:
    pairs = (line.split() for line in HASHES.read_text().splitlines() if line.strip())
    return {name: digest for digest, name in pairs}


def fetch(cache: Path, name: str, digest: str) -> bytes:
    path = cache / name
    if path.exists():
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() == digest:
            return data
    for attempt in range(4):
        try:
            with urllib.request.urlopen(URL + name, timeout=60) as r:
                data = r.read()
            break
        except OSError:
            if attempt == 3:
                raise
            time.sleep(2**attempt)
    if hashlib.sha256(data).hexdigest() != digest:
        raise SystemExit(f"{name}: checksum mismatch")
    path.write_bytes(data)
    return data


def first_signal(dat: bytes) -> np.ndarray:
    """First channel of a two-channel WFDB format-212 file, in mV (gain 200, zero 1024)."""
    b = np.frombuffer(dat, dtype=np.uint8).reshape(-1, 3).astype(np.int32)
    v = b[:, 0] | ((b[:, 1] & 0x0F) << 8)
    v = np.where(v > 2047, v - 4096, v)
    return (v - 1024) / 200.0


def annotations(atr: bytes) -> tuple[np.ndarray, list[tuple[int, int]]]:
    words = np.frombuffer(atr, dtype="<u2").astype(int)
    beats: list[int] = []
    flutter: list[tuple[int, int]] = []
    onset = None
    t = i = 0
    while i < len(words):
        code, value = words[i] >> 10, words[i] & 0x3FF
        i += 1
        if code == 0 and value == 0:
            break
        if code == 59:  # SKIP: 32-bit interval, high word first
            delta = (words[i] << 16) | words[i + 1]
            t += delta - (1 << 32) if delta >= 1 << 31 else delta
            i += 2
        elif code == 63:  # AUX: text, padded to an even length
            i += (value + 1) // 2
        elif code < 60:  # 60..62 (NUM, SUB, CHN) carry no time
            t += value
            if code in BEAT_CODES:
                beats.append(t)
            elif code == VF_ON:
                onset = t
            elif code == VF_OFF and onset is not None:
                flutter.append((onset, t))
                onset = None
    return np.array(beats), flutter


def score(true: np.ndarray, found: np.ndarray) -> tuple[int, np.ndarray]:
    i = j = 0
    offsets = []
    while i < len(true) and j < len(found):
        d = found[j] - true[i]
        if abs(d) <= MATCH:
            offsets.append(d)
            i += 1
            j += 1
        elif d < 0:
            j += 1
        else:
            i += 1
    return len(offsets), np.array(offsets)


def run_record(record: str, exe: Path, cache: Path, hashes: dict[str, str], precision: str) -> tuple:
    dat, atr = (fetch(cache, f"{record}.{e}", hashes[f"{record}.{e}"]) for e in ("dat", "atr"))
    out = subprocess.run(
        [str(exe), str(FS), "60", precision], input=first_signal(dat).tobytes(), stdout=subprocess.PIPE, check=True
    )
    found = np.array(out.stdout.split(), dtype=int)
    if np.any(np.diff(found) < int(0.200 * FS)):
        raise SystemExit(f"{record}: r_index not increasing by at least the refractory period")
    true, flutter = annotations(atr)

    def keep(x: np.ndarray) -> np.ndarray:
        mask = x > SKIP
        for a, b in flutter:
            mask &= (x < a - MATCH) | (x > b + MATCH)
        return x[mask]

    true, found = keep(true), keep(found)
    tp, offsets = score(true, found)
    return record, len(true), tp, len(true) - tp, len(found) - tp, offsets


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=Path("build/biodsp_ecg_rpeaks"))
    parser.add_argument("--cache", type=Path, default=Path("build/mitdb"))
    parser.add_argument("--all", action="store_true", help="all 48 records instead of the CI subset")
    parser.add_argument("--min-se", type=float, help="minimum sensitivity, percent")
    parser.add_argument("--min-ppv", type=float, help="minimum positive predictivity, percent")
    parser.add_argument("--float", action="store_true", help="score the single-precision pipeline")
    args = parser.parse_args()
    precision = "float" if args.float else "double"
    # The subset is deliberately harder than the database as a whole.
    min_se = args.min_se if args.min_se is not None else (99.6 if args.all else 99.2)
    min_ppv = args.min_ppv if args.min_ppv is not None else (99.7 if args.all else 99.1)

    hashes = load_hashes()
    records = sorted({n[:3] for n in hashes}) if args.all else SUBSET
    args.cache.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(4) as pool:
        rows = list(pool.map(lambda r: run_record(r, args.exe, args.cache, hashes, precision), records))

    print(f"{'record':>6} {'beats':>6} {'FN':>4} {'FP':>4} {'median dt ms':>13}")
    for record, beats, _, fn, fp, offsets in rows:
        print(f"{record:>6} {beats:>6} {fn:>4} {fp:>4} {1000 * np.median(offsets) / FS:>13.1f}")
    beats, tp, fn, fp = (sum(r[k] for r in rows) for k in (1, 2, 3, 4))
    late = np.mean(np.abs(np.concatenate([r[5] for r in rows])) > 0.050 * FS)
    se, ppv = 100 * tp / beats, 100 * tp / (tp + fp)
    print(f"{precision}: {len(rows)} records, {beats} beats: Se {se:.2f}%  PPV {ppv:.2f}%  FN {fn}  FP {fp}  |dt|>50ms {late:.2%}")
    if se < min_se or ppv < min_ppv:
        print(f"below the required Se {min_se}% / PPV {min_ppv}%")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
