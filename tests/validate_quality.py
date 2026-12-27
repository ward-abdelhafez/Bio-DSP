#!/usr/bin/env python3
"""Check EcgPipeline::quality() against beat detection errors under recorded noise.

Noise from the MIT-BIH Noise Stress Test Database (electrode motion, muscle, baseline
wander; Moody et al. 1984) is added to MIT-BIH Arrhythmia records at several SNRs.
quality() is read every 10 s. A window is good if missed plus false beats are at most
10 % of its true beats. SNR is defined as in the noise database: signal power is the
median QRS peak-to-peak squared over 8, noise power its mean variance per second.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

import validate_mitbih as mit

FS = mit.FS
WINDOW = 10 * FS
LAG = FS // 5  # beats are reported about 200 ms after R
NOISE = {
    "bw": "15f68280aba8b006f5497c14da44b558e68caaabc2afc5c4b710eea779b7512c",
    "em": "4f9416a04b2bed98081ee3118c1282f9e35321bfd5da96ce48056a3fe147358d",
    "ma": "40bda613a3e65adb277df1b72f8a41d2c1c2e0131ea4ec1e03cf1e2cd68199c4",
}
SNRS = (12, 6, 0, -6)
# Not used to fit the coefficients in ecg.hpp.
SUBSET = ["100", "105", "200", "210", "213", "221", "228", "231"]
LIMITS = {"AUC": 0.93, "clean kept": 0.96, "bad caught": 0.80, "good kept": 0.88}


def auc(score: np.ndarray, good: np.ndarray) -> float:
    """Chance that a good window scores above a bad one; ties count half."""
    _, inverse, counts = np.unique(score, return_inverse=True, return_counts=True)
    rank = (np.cumsum(counts) - (counts - 1) / 2)[inverse]
    n = good.sum()
    return (rank[good].sum() - n * (n + 1) / 2) / (n * (~good).sum())


def windows(job: tuple) -> list[tuple[bool, float, bool]]:
    x, beats, flutter, noise, snr, exe, precision = job
    if noise is not None:
        qrs = np.median([np.ptp(x[i - 18 : i + 18]) for i in beats[5:300]])
        n = np.resize(noise, len(x))
        power = np.mean(n[: len(n) // FS * FS].reshape(-1, FS).var(axis=1))
        x = x + n * np.sqrt(qrs**2 / 8 / power / 10 ** (snr / 10))
    text = subprocess.run([str(exe), str(FS), "60", precision, str(WINDOW)], input=x.tobytes(), stdout=subprocess.PIPE,
                          check=True).stdout.split()
    found = np.array([v for k, v in zip(text[::2], text[1::2]) if k == b"R"], dtype=int)
    quality = np.array([v for k, v in zip(text[::2], text[1::2]) if k == b"Q"], dtype=float)
    miss, false = np.ones(len(beats), bool), np.ones(len(found), bool)
    i = j = 0
    while i < len(beats) and j < len(found):
        d = found[j] - beats[i]
        if abs(d) <= mit.MATCH:
            miss[i] = false[j] = False
        i, j = i + (d >= -mit.MATCH), j + (d <= mit.MATCH)
    rows = []
    for k in range(1, len(quality)):
        end = (k + 1) * WINDOW
        if any(a - WINDOW < end < b + 2 * WINDOW for a, b in flutter):
            continue
        t, f = ((v > end - WINDOW - LAG) & (v <= end - LAG) for v in (beats, found))
        if t.sum() >= 3:
            rows.append((noise is None, quality[k], miss[t].sum() + false[f].sum() <= 0.1 * t.sum()))
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, default=Path("build/biodsp_ecg_rpeaks"))
    parser.add_argument("--cache", type=Path, default=Path("build/mitdb"))
    parser.add_argument("--all", action="store_true", help="all unpaced records instead of the CI subset")
    parser.add_argument("--float", action="store_true", help="score the single-precision pipeline")
    args = parser.parse_args()
    precision = "float" if args.float else "double"
    hashes = mit.load_hashes()
    records = sorted({n[:3] for n in hashes} - mit.PACED) if args.all else SUBSET
    args.cache.mkdir(parents=True, exist_ok=True)

    noises = {}
    for name, digest in NOISE.items():
        v = mit.first_signal(mit.fetch(args.cache, f"{name}.dat", digest, "https://physionet.org/files/nstdb/1.0.0/"))
        noises[name] = v - v.mean()

    def run(record: str) -> list:
        x = mit.first_signal(mit.fetch(args.cache, f"{record}.dat", hashes[f"{record}.dat"]))
        beats, _, flutter, _ = mit.annotations(mit.fetch(args.cache, f"{record}.atr", hashes[f"{record}.atr"]))
        rows = windows((x, beats, flutter, None, 0, args.exe, precision))
        for noise in noises.values():
            for snr in SNRS:
                rows += windows((x, beats, flutter, noise, snr, args.exe, precision))
        return rows

    with ThreadPoolExecutor(4) as pool:
        rows = [r for part in pool.map(run, records) for r in part]
    clean, quality, good = (np.array(c) for c in zip(*rows))
    high = quality > 0.5
    result = {
        "AUC": auc(quality, good),
        "clean kept": high[clean].mean(),
        "bad caught": (~high[~good]).mean(),
        "good kept": high[good].mean(),
    }
    print(f"{precision}: {len(records)} records, {len(rows)} windows of 10 s, {1 - good.mean():.0%} bad")
    print("  ".join(f"{k} {v:.3f}" for k, v in result.items()))
    for low in (0.0, 0.1, 0.3, 0.5, 0.7, 0.9):
        top = {0.0: 0.1, 0.1: 0.3, 0.3: 0.5, 0.5: 0.7, 0.7: 0.9, 0.9: 1.01}[low]
        m = (quality >= low) & (quality < top)
        if m.any():
            print(f"quality {low:.1f}-{min(top, 1.0):.1f}: {m.sum():6d} windows, {good[m].mean():.0%} good")
    failed = [f"{k} {result[k]:.3f} < {v}" for k, v in LIMITS.items() if result[k] < v]
    if failed:
        print("below the limit: " + ", ".join(failed))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
