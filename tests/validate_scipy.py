#!/usr/bin/env python3
"""Validate Bio-DSP numerics against SciPy / NumPy."""

from __future__ import annotations

import argparse
import ctypes
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from scipy import signal


ROOT = Path(__file__).resolve().parents[1]


def find_cli(explicit: str | None) -> Path:
    if explicit:
        p = Path(explicit)
        if p.exists():
            return p
        raise SystemExit(f"CLI not found: {explicit}")
    for cand in (ROOT / "build" / "biodsp_cli", ROOT / "build-san" / "biodsp_cli"):
        if cand.exists():
            return cand
    raise SystemExit("biodsp_cli not found; build the project first")


def find_lib(explicit: str | None) -> Path | None:
    if explicit:
        p = Path(explicit)
        return p if p.exists() else None
    for cand in (ROOT / "build" / "libbiodsp.so", ROOT / "build-san" / "libbiodsp.so"):
        if cand.exists():
            return cand
    return None


def write_csv(path: Path, x: np.ndarray) -> None:
    np.savetxt(path, x, fmt="%.17g")


def read_filtered_csv(path: Path) -> np.ndarray:
    data = np.genfromtxt(path, delimiter=",", names=True)
    if data.dtype.names and "filtered" in data.dtype.names:
        return np.asarray(data["filtered"], dtype=np.float64)
    raw = np.loadtxt(path, delimiter=",", skiprows=1)
    return np.asarray(raw, dtype=np.float64)


def run_cli(cli: Path, args: list[str], output: Path) -> None:
    cmd = [str(cli), *args, "--output", str(output)]
    subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL)


def synth_ecg(fs: float, seconds: float, bpm: float = 72.0, seed: int = 7) -> tuple[np.ndarray, np.ndarray]:
    rng = np.random.default_rng(seed)
    n = int(round(seconds * fs))
    t = np.arange(n) / fs
    rr = 60.0 / bpm
    x = np.zeros(n)
    r_times = []
    beat = 0
    while True:
        r = (beat + 0.40) * rr
        if r > seconds + 0.5:
            break
        r_times.append(r)
        # Match include/biodsp/synthetic.hpp Gaussians.
        def g(mu, sigma, amp):
            return amp * np.exp(-0.5 * ((t - mu) / sigma) ** 2)

        x += g(r - 0.18, 0.025, 0.12)
        x += g(r - 0.04, 0.012, -0.15)
        x += g(r, 0.012, 1.00)
        x += g(r + 0.04, 0.012, -0.25)
        x += g(r + 0.22, 0.040, 0.30)
        beat += 1
    x += 0.05 * np.sin(2 * np.pi * 0.25 * t)
    x += 0.08 * np.sin(2 * np.pi * 50.0 * t)
    x += 0.02 * rng.normal(size=n)
    r_idx = np.array([int(round(rt * fs)) for rt in r_times if 0 <= rt * fs < n], dtype=int)
    return x, r_idx


def check_bandpass(cli: Path) -> None:
    fs = 250.0
    rng = np.random.default_rng(1)
    n = 2000
    t = np.arange(n) / fs
    x = (
        np.sin(2 * np.pi * 10 * t)
        + 0.4 * np.sin(2 * np.pi * 40 * t)
        + 0.3 * np.sin(2 * np.pi * 50 * t)
        + 0.05 * rng.normal(size=n)
    )
    sos = signal.butter(4, [5.0, 15.0], btype="bandpass", fs=fs, output="sos")
    ref = signal.sosfilt(sos, x)
    with tempfile.TemporaryDirectory() as td:
        inp = Path(td) / "in.csv"
        out = Path(td) / "out.csv"
        write_csv(inp, x)
        run_cli(cli, ["filter", "--fs", str(fs), "--low", "5", "--high", "15", "--order", "4", "--input", str(inp)], out)
        y = read_filtered_csv(out)
    settle = int(fs)
    err = np.max(np.abs(y[settle:] - ref[settle:]))
    print(f"bandpass max abs err after settle: {err:.3e}")
    if err > 1e-9:
        raise SystemExit(f"bandpass mismatch: {err}")


def check_notch(cli: Path, f0: float) -> None:
    fs = 250.0
    rng = np.random.default_rng(2)
    n = 2000
    t = np.arange(n) / fs
    x = np.sin(2 * np.pi * 10 * t) + 0.5 * np.sin(2 * np.pi * f0 * t) + 0.02 * rng.normal(size=n)
    b, a = signal.iirnotch(f0, 30.0, fs=fs)
    ref = signal.lfilter(b, a, x)
    with tempfile.TemporaryDirectory() as td:
        inp = Path(td) / "in.csv"
        out = Path(td) / "out.csv"
        write_csv(inp, x)
        run_cli(cli, ["notch", "--fs", str(fs), "--freq", str(f0), "--q", "30", "--input", str(inp)], out)
        y = read_filtered_csv(out)
    settle = int(fs)
    err = np.max(np.abs(y[settle:] - ref[settle:]))
    print(f"notch {f0:.0f} Hz max abs err after settle: {err:.3e}")
    if err > 1e-9:
        raise SystemExit(f"notch mismatch: {err}")


def sliding_rms(x: np.ndarray, win: int) -> np.ndarray:
    out = np.zeros_like(x)
    csum = np.cumsum(np.insert(x * x, 0, 0.0))
    for i in range(len(x)):
        a = max(0, i + 1 - win)
        n = i + 1 - a
        out[i] = math.sqrt(max(0.0, (csum[i + 1] - csum[a]) / n))
    return out


def check_emg(cli: Path) -> None:
    fs = 1000.0
    rng = np.random.default_rng(3)
    n = 4000
    t = np.arange(n) / fs
    x = 0.02 * rng.normal(size=n) + 0.03 * np.sin(2 * np.pi * 50 * t)
    burst = (t >= 1.0) & (t < 2.5)
    x[burst] += 0.4 * (
        np.sin(2 * np.pi * 40 * t[burst])
        + 0.7 * np.sin(2 * np.pi * 80 * t[burst])
        + 0.5 * np.sin(2 * np.pi * 120 * t[burst])
    )
    # Match EMG pipeline: notch + bandpass 20-450 order 4, then RMS of |bp|.
    b, a = signal.iirnotch(50.0, 30.0, fs=fs)
    y = signal.lfilter(b, a, x)
    sos = signal.butter(4, [20.0, 450.0], btype="bandpass", fs=fs, output="sos")
    bp = signal.sosfilt(sos, y)
    win = int(round(0.100 * fs))
    ref = sliding_rms(np.abs(bp), win)
    with tempfile.TemporaryDirectory() as td:
        inp = Path(td) / "in.csv"
        outp = Path(td) / "out.csv"
        write_csv(inp, x)
        run_cli(cli, ["emg", "--fs", str(fs), "--threshold", "0.05", "--input", str(inp)], outp)
        data = np.genfromtxt(outp, delimiter=",", names=True)
        env = np.asarray(data["envelope"], dtype=np.float64)
    settle = int(fs)
    err = np.max(np.abs(env[settle:] - ref[settle:]))
    print(f"EMG envelope max abs err after settle: {err:.3e}")
    if err > 1e-8:
        raise SystemExit(f"EMG envelope mismatch: {err}")


def eeg_band_powers(window: np.ndarray, fs: float) -> dict[str, float]:
    n = len(window)
    w = np.hanning(n)
    spec = np.fft.rfft((window - np.mean(window)) * w)
    p = np.abs(spec) ** 2
    freqs = np.fft.rfftfreq(n, d=1.0 / fs)
    bands = {
        "delta": (0.5, 4.0, False),
        "theta": (4.0, 8.0, False),
        "alpha": (8.0, 13.0, False),
        "beta": (13.0, 30.0, False),
        "gamma": (30.0, 45.0, True),
    }
    out = {}
    total = 0.0
    for k, f in enumerate(freqs):
        if 0.5 <= f <= 45.0:
            total += p[k]
    for name, (lo, hi, last) in bands.items():
        s = 0.0
        for k, f in enumerate(freqs):
            inside = (lo <= f <= hi) if last else (lo <= f < hi)
            if inside:
                s += p[k]
        out[name + "_abs"] = s
        out[name + "_rel"] = 0.0 if total == 0 else s / total
    return out


def check_eeg(cli: Path) -> None:
    fs = 256.0
    nwin = 256
    hop = 128
    rng = np.random.default_rng(4)
    n = 256 * 6
    t = np.arange(n) / fs
    x = (
        1.2 * np.sin(2 * np.pi * 2 * t)
        + 0.8 * np.sin(2 * np.pi * 6 * t)
        + 1.0 * np.sin(2 * np.pi * 10 * t)
        + 0.5 * np.sin(2 * np.pi * 20 * t)
        + 0.25 * np.sin(2 * np.pi * 40 * t)
        + 0.05 * rng.normal(size=n)
        + 50.0  # electrode offset
    )
    with tempfile.TemporaryDirectory() as td:
        inp = Path(td) / "in.csv"
        outp = Path(td) / "out.csv"
        write_csv(inp, x)
        run_cli(
            cli,
            ["eeg", "--fs", str(fs), "--window", "256", "--hop", str(hop), "--input", str(inp)],
            outp,
        )
        data = np.genfromtxt(outp, delimiter=",", names=True)
    ready = np.where(np.asarray(data["spectrum_ready"]) == 1)[0]
    if len(ready) < 3:
        raise SystemExit("EEG produced too few spectra")
    max_abs = 0.0
    max_rel = 0.0
    for idx in ready:
        start = idx + 1 - nwin
        ref = eeg_band_powers(x[start : idx + 1], fs)
        for band in ("delta", "theta", "alpha", "beta", "gamma"):
            got = float(data[f"{band}_abs"][idx])
            exp = ref[f"{band}_abs"]
            abs_err = abs(got - exp)
            rel_err = abs_err / max(1.0, abs(exp))
            max_abs = max(max_abs, abs_err)
            max_rel = max(max_rel, rel_err)
            if abs_err > 1e-8 and rel_err > 1e-8:
                raise SystemExit(f"EEG {band} mismatch at {idx}: got {got} expected {exp}")
    print(f"EEG band power max abs err: {max_abs:.3e}  max rel: {max_rel:.3e}")


def rmssd(rr_ms: np.ndarray) -> float:
    d = np.diff(rr_ms)
    return float(np.sqrt(np.mean(d * d)))


def check_ecg(cli: Path) -> None:
    fs = 250.0
    seconds = 16.0
    x, r_true = synth_ecg(fs, seconds, bpm=72.0, seed=7)
    with tempfile.TemporaryDirectory() as td:
        inp = Path(td) / "in.csv"
        outp = Path(td) / "out.csv"
        write_csv(inp, x)
        run_cli(cli, ["ecg", "--fs", str(fs), "--notch", "1", "--notch-hz", "50", "--input", str(inp)], outp)
        data = np.genfromtxt(outp, delimiter=",", names=True)
    det = np.asarray(data["r_index"][np.asarray(data["r_peak"]) == 1], dtype=int)
    # Ignore detections in the first 2.5 s learning window.
    det = det[det >= int(2.5 * fs)]
    r_true = r_true[r_true >= int(2.5 * fs)]
    if len(det) == 0 or len(r_true) == 0:
        raise SystemExit("ECG produced no peaks")
    errors_ms = []
    matched = 0
    used = set()
    for rt in r_true:
        j = int(np.argmin(np.abs(det - rt)))
        if j in used:
            continue
        dt = abs(int(det[j]) - int(rt))
        if dt <= int(0.080 * fs):
            matched += 1
            used.add(j)
            errors_ms.append(1000.0 * dt / fs)
    rate = matched / len(r_true)
    med = float(np.median(errors_ms)) if errors_ms else 1e9
    print(f"ECG detection rate: {rate:.3f}  median |dt|: {med:.2f} ms  peaks={len(det)}")
    if rate < 0.95:
        raise SystemExit(f"ECG detection rate too low: {rate}")
    if len(det) - matched > 0:
        raise SystemExit(f"ECG false detections: {len(det) - matched}")
    if med > 20.0:
        raise SystemExit(f"ECG timing error too high: {med} ms")

    bpm = float(data["bpm"][-1])
    print(f"ECG BPM: {bpm:.2f}")
    if abs(bpm - 72.0) > 2.0:
        raise SystemExit(f"ECG BPM off: {bpm}")

    rr_true = np.diff(r_true) * 1000.0 / fs
    rr_det = np.diff(det) * 1000.0 / fs
    if len(rr_det) >= 2 and len(rr_true) >= 2:
        r_det = rmssd(rr_det)
        r_ref = rmssd(rr_true)
        print(f"ECG RMSSD det={r_det:.2f} ms truth={r_ref:.2f} ms")
        if abs(r_det - r_ref) > 5.0:
            raise SystemExit(f"ECG RMSSD mismatch: {r_det} vs {r_ref}")


def check_ctypes(lib_path: Path) -> None:
    lib = ctypes.CDLL(str(lib_path))
    lib.biodsp_version.restype = ctypes.c_char_p
    ver = lib.biodsp_version().decode()
    if ver != "1.3.0":
        raise SystemExit(f"unexpected version {ver}")
    lib.biodsp_bandpass_create.argtypes = [
        ctypes.POINTER(ctypes.c_void_p),
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_double,
        ctypes.c_int,
    ]
    lib.biodsp_bandpass_create.restype = ctypes.c_int
    lib.biodsp_bandpass_process.argtypes = [ctypes.c_void_p, ctypes.c_double]
    lib.biodsp_bandpass_process.restype = ctypes.c_double
    lib.biodsp_bandpass_destroy.argtypes = [ctypes.c_void_p]
    handle = ctypes.c_void_p()
    rc = lib.biodsp_bandpass_create(ctypes.byref(handle), 250.0, 5.0, 15.0, 4)
    if rc != 0 or not handle.value:
        raise SystemExit("ctypes bandpass create failed")
    y = lib.biodsp_bandpass_process(handle, 0.25)
    lib.biodsp_bandpass_destroy(handle)
    if not math.isfinite(y):
        raise SystemExit("ctypes process returned non-finite")
    print("ctypes C99 ABI smoke: ok")


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cli", default=None)
    parser.add_argument("--lib", default=None)
    args = parser.parse_args()
    cli = find_cli(args.cli)
    check_bandpass(cli)
    check_notch(cli, 50.0)
    check_notch(cli, 60.0)
    check_emg(cli)
    check_eeg(cli)
    check_ecg(cli)
    lib = find_lib(args.lib)
    if lib is not None:
        check_ctypes(lib)
    print("validate_scipy.py: all checks passed")
    return 0


if __name__ == "__main__":
    sys.exit(main())
