#!/usr/bin/env python3
"""Sample-by-sample Python streaming benchmarks vs Bio-DSP C++."""

from __future__ import annotations

import argparse
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy import signal


def percentile(values: np.ndarray, q: float) -> float:
    return float(np.percentile(values, q))


def summarize(lat_ns: np.ndarray, total_s: float, n: int) -> dict:
    return {
        "p50_ns": percentile(lat_ns, 50),
        "p99_ns": percentile(lat_ns, 99),
        "mean_ns": float(np.mean(lat_ns)),
        "samples_per_sec": n / total_s,
    }


def synth_ecg(n: int, fs: float = 250.0) -> np.ndarray:
    t = np.arange(n) / fs
    return np.sin(2 * np.pi * 10 * t) + 0.05 * np.sin(2 * np.pi * 50 * t)


def bench_ecg(n: int = 4000) -> dict:
    fs = 250.0
    x = synth_ecg(n, fs)
    sos = signal.butter(2, [5.0, 15.0], btype="bandpass", fs=fs, output="sos")
    zi = signal.sosfilt_zi(sos) * 0.0
    b, a = signal.iirnotch(50.0, 30.0, fs=fs)
    zn = signal.lfilter_zi(b, a) * 0.0
    mwi_len = int(round(0.150 * fs))
    buf = np.zeros(mwi_len)
    idx = 0
    acc = 0.0
    dhist = [0.0, 0.0, 0.0, 0.0]
    lat = np.zeros(n)
    t0 = time.perf_counter()
    for i, sample in enumerate(x):
        t1 = time.perf_counter_ns()
        y, zn = signal.lfilter(b, a, [sample], zi=zn)
        y, zi = signal.sosfilt(sos, y, zi=zi)
        bp = float(y[0])
        d = (2 * bp + dhist[0] - dhist[2] - 2 * dhist[3]) / 8.0
        dhist = [bp, dhist[0], dhist[1], dhist[2]]
        sq = d * d
        acc += sq - buf[idx]
        buf[idx] = sq
        idx = (idx + 1) % mwi_len
        _integ = acc / mwi_len
        t2 = time.perf_counter_ns()
        lat[i] = t2 - t1
    total = time.perf_counter() - t0
    return summarize(lat, total, n)


def bench_emg(n: int = 4000) -> dict:
    fs = 1000.0
    t = np.arange(n) / fs
    x = 0.2 * np.sin(2 * np.pi * 80 * t)
    sos = signal.butter(4, [20.0, 450.0], btype="bandpass", fs=fs, output="sos")
    zi = signal.sosfilt_zi(sos) * 0.0
    b, a = signal.iirnotch(50.0, 30.0, fs=fs)
    zn = signal.lfilter_zi(b, a) * 0.0
    win = int(round(0.100 * fs))
    buf = np.zeros(win)
    idx = 0
    acc = 0.0
    lat = np.zeros(n)
    t0 = time.perf_counter()
    for i, sample in enumerate(x):
        t1 = time.perf_counter_ns()
        y, zn = signal.lfilter(b, a, [sample], zi=zn)
        y, zi = signal.sosfilt(sos, y, zi=zi)
        rect = abs(float(y[0]))
        acc += rect * rect - buf[idx]
        buf[idx] = rect * rect
        idx = (idx + 1) % win
        _env = math.sqrt(max(0.0, acc / win))
        t2 = time.perf_counter_ns()
        lat[i] = t2 - t1
    total = time.perf_counter() - t0
    return summarize(lat, total, n)


def bench_eeg(n: int = 4000) -> dict:
    fs = 256.0
    window = 256
    hop = 128
    t = np.arange(n) / fs
    x = np.sin(2 * np.pi * 10 * t)
    hist = np.zeros(window)
    filled = 0
    since = 0
    hann = np.hanning(window)
    lat = np.zeros(n)
    t0 = time.perf_counter()
    for i, sample in enumerate(x):
        t1 = time.perf_counter_ns()
        hist[:-1] = hist[1:]
        hist[-1] = sample
        filled = min(window, filled + 1)
        since += 1
        if filled == window and since >= hop:
            spec = np.fft.rfft((hist - hist.mean()) * hann)
            p = np.abs(spec) ** 2
            _ = float(np.sum(p))
            since = 0
        t2 = time.perf_counter_ns()
        lat[i] = t2 - t1
    total = time.perf_counter() - t0
    return summarize(lat, total, n)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cpp-json", default=None)
    parser.add_argument("--out", default=None)
    args = parser.parse_args()

    py = {"ecg": bench_ecg(), "emg": bench_emg(), "eeg": bench_eeg()}
    print("Bio-DSP Python streaming benchmark (sample-by-sample SciPy/NumPy)")
    for name, s in py.items():
        print(
            f"{name.upper()}  p50={s['p50_ns']:.1f} ns/sample  p99={s['p99_ns']:.1f} ns/sample  "
            f"mean={s['mean_ns']:.1f} ns/sample  throughput={s['samples_per_sec']:.1f} samples/s"
        )

    result = {"python": py}
    if args.cpp_json:
        cpp = json.loads(Path(args.cpp_json).read_text())
        result["cpp"] = cpp
        print("C++ vs Python throughput ratio (C++ / Python):")
        for name in ("ecg", "emg", "eeg"):
            ratio = cpp[name]["samples_per_sec"] / py[name]["samples_per_sec"]
            print(f"  {name.upper()}: {ratio:.1f}x")
    if args.out:
        Path(args.out).write_text(json.dumps(result, indent=2) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
