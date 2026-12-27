#!/usr/bin/env python3
"""Build for microcontrollers, run on an emulated Cortex-M, compare with desktop.

Needs arm-none-eabi-g++ (with newlib) and qemu-system-arm. ESP32 code is
compiled too when xtensa-esp32-elf-g++ is on PATH (required with --esp32).
QEMU can count instructions but does not model how long they take, so nothing here
measures speed.
"""

from __future__ import annotations

import argparse
import math
import shutil
import struct
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
MCU = ROOT / "tests" / "mcu"
WARN = ["-Wall", "-Wextra", "-Wpedantic", "-Werror"]
TARGETS = {
    # Single-precision FPU: double arithmetic is done in software.
    "cortex-m4f": ("mps2-an386", ["-mcpu=cortex-m4", "-mthumb", "-mfloat-abi=hard", "-mfpu=fpv4-sp-d16"]),
    # Double-precision FPU (STM32F7x7/H7 class).
    "cortex-m7": ("mps2-an500", ["-mcpu=cortex-m7", "-mthumb", "-mfloat-abi=hard", "-mfpu=fpv5-d16"]),
}
UNIT_TESTS = [
    "test_main", "test_ring_buffer", "test_filters", "test_artifact", "test_ecg", "test_ecg_robust",
    "test_emg", "test_eeg", "test_robustness", "test_c_api", "test_pr_c", "test_float", "test_max_fs", "test_multi_eeg",
    "test_hrv", "test_quality",
]
# Absolute below 1, relative above. Coefficients come from each platform's libm,
# so the last bits may differ.
TOL = {"double": 1e-9, "float": 1e-4}
PIPES = {1: "ECG", 2: "EMG", 3: "EEG-256"}


def sh(cmd: list, **kw) -> str:
    p = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, **kw)
    if p.returncode != 0:
        raise RuntimeError(f"{' '.join(map(str, cmd))}\nexit {p.returncode}\n{p.stdout[-3000:]}{p.stderr[-3000:]}")
    return p.stdout


def arm_build(out: Path, flags: list, sources: list, extra: list) -> Path:
    startup = out.with_suffix(".startup.o")
    sh(["arm-none-eabi-gcc", *flags, "-O2", "-c", MCU / "startup.c", "-o", startup])
    sh(["arm-none-eabi-g++", "-std=c++20", "-O2", *WARN, *flags, *extra, "-ffunction-sections",
        "-fdata-sections", f"-I{ROOT / 'include'}", f"-I{ROOT / 'tests'}", *sources, startup,
        f"-T{MCU / 'mps2.ld'}", "-nostartfiles", "--specs=rdimon.specs", "-Wl,--gc-sections", "-o", out])
    return out


def qemu(machine: str, elf: Path, count: bool = False) -> str:
    icount = ["-icount", "shift=0"] if count else []
    return sh(["qemu-system-arm", "-M", machine, "-nographic", "-monitor", "none", "-serial", "none", *icount,
               "-semihosting-config", "enable=on,target=native", "-kernel", elf], timeout=300,
              stdin=subprocess.DEVNULL)


def parse(text: str) -> tuple[dict, list, dict]:
    out: dict[str, list] = {}
    beats, sizes = [], {}
    lines = text.splitlines()
    if not lines or lines[-1] != "DONE":
        raise RuntimeError("parity program did not finish")
    for line in lines:
        f = line.split()
        if f[0] == "OUT":
            out.setdefault(f[1], []).append([struct.unpack(">d", bytes.fromhex(v))[0] for v in f[2:]])
        elif f[0] == "BEAT":
            beats.append(int(f[1]))
        elif f[0] == "SIZE":
            sizes[f[1]] = [int(v) for v in f[2:]]
    return out, beats, sizes


def text_size(tool: str, path: Path) -> int:
    return int(sh([tool, path]).splitlines()[1].split()[0])


def check_target(name: str, host_text: str, work: Path) -> list[str]:
    machine, flags = TARGETS[name]
    log = []
    units = qemu(machine, arm_build(work / f"{name}-unit.elf", flags,
                                    [ROOT / "tests" / f"{t}.cpp" for t in UNIT_TESTS] + [ROOT / "src" / "biodsp_c.cpp"],
                                    ["-DBIODSP_STATIC"]))
    log.append(f"[{name}] unit tests in QEMU: {units.strip().splitlines()[-1]}")

    strict = ["-fno-exceptions", "-fno-rtti"]
    for precision, define in (
        ("double", []),
        ("float", ["-DBIODSP_C_SINGLE_PRECISION"]),
        ("small", ["-DBIODSP_C_SINGLE_PRECISION", "-DBIODSP_C_ECG_MAX_FS=250", "-DBIODSP_C_EMG_MAX_FS=1000",
                   "-DBIODSP_C_EEG_MAX_FS=256"]),
    ):
        defs = ["-DBIODSP_STATIC", "-DBIODSP_C_NO_HEAP", *define]
        test_c, lib = work / f"{name}-c-{precision}.o", work / f"{name}-clib-{precision}.o"
        sh(["arm-none-eabi-gcc", "-std=c99", "-O2", *WARN, *flags, *defs, f"-I{ROOT / 'include'}",
            "-c", ROOT / "tests" / "test_c_static.c", "-o", test_c])
        sh(["arm-none-eabi-g++", "-std=c++20", "-O2", *WARN, *flags, *defs, *strict, f"-I{ROOT / 'include'}",
            "-c", ROOT / "src" / "biodsp_c.cpp", "-o", lib])
        heap = [s for s in sh(["arm-none-eabi-nm", "-u", lib]).split() if s.startswith(("_Zn", "_Zd", "malloc", "free"))]
        if heap:
            raise RuntimeError(f"{name}: BIODSP_C_NO_HEAP library still refers to {heap}")
        result = qemu(machine, arm_build(work / f"{name}-c-{precision}.elf", flags, [test_c, lib], strict))
        log.append(f"[{name}] C API without heap, {precision}: {result.strip().splitlines()[-1]}")

    out, beats, sizes = parse(qemu(machine, arm_build(work / f"{name}-parity.elf", flags, [MCU / "parity.cpp"], strict), count=True))
    ref, ref_beats, ref_sizes = parse(host_text)
    if out.keys() != ref.keys() or not all(s[0] == 1 for s in [*sizes.values(), *ref_sizes.values()]):
        raise RuntimeError(f"{name}: a pipeline is missing or failed to configure")
    if beats != ref_beats or len(beats) < 40:
        raise RuntimeError(f"{name}: beats differ from desktop: {beats} vs {ref_beats}")
    log.append(f"[{name}] R peaks: all {len(beats)} at the same sample as on desktop")
    for pipe, rows in ref.items():
        tol = TOL["float" if pipe.endswith("-float") else "double"]
        if len(rows) != len(out[pipe]):
            raise RuntimeError(f"{name}: {pipe} has a different number of samples")
        diffs = [abs(a - b) / max(1.0, abs(a)) for ra, rb in zip(rows, out[pipe]) for a, b in zip(ra, rb)]
        worst = max(diffs)
        if not all(math.isfinite(d) for d in diffs) or worst > tol:
            raise RuntimeError(f"{name}: {pipe} differs from desktop by {worst:.3g} (limit {tol:g})")
        same = sum(d == 0.0 for d in diffs) / len(diffs)
        _, ram, cfg_stack, run_stack, instr, instr_max = sizes[pipe]
        log.append(f"[{name}] {pipe:21s} max error vs desktop {worst:.1e} ({100 * same:.0f}% bit-identical)  "
                   f"object {ram} B  stack configure {cfg_stack} B, process {run_stack} B  "
                   f"instructions per sample {instr}, worst {instr_max}")

    def code_size(k: int, sample: str) -> int:
        elf = arm_build(work / f"{name}-fp{k}-{sample}.elf", flags, [MCU / "footprint.cpp"],
                        [*strict, "-Os", f"-DBIODSP_FOOTPRINT={k}", f"-DBIODSP_SAMPLE={sample}"])
        return text_size("arm-none-eabi-size", elf)

    base = code_size(0, "double")
    for k, pipe in PIPES.items():
        sizes_by_type = ", ".join(f"{t} {code_size(k, t) - base} B" for t in ("double", "float"))
        log.append(f"[{name}] {pipe:8s} code {sizes_by_type} (-Os, with the libm functions it uses)")
    return log


def check_esp32(work: Path) -> list[str]:
    log = []
    for k, pipe in PIPES.items():
        obj = work / f"esp32-fp{k}.o"
        sh(["xtensa-esp32-elf-g++", "-std=c++20", "-Os", *WARN, "-fno-exceptions", "-fno-rtti", "-mlongcalls",
            f"-I{ROOT / 'include'}", f"-DBIODSP_FOOTPRINT={k}", "-DBIODSP_SAMPLE=float",
            "-Wdouble-promotion", "-c", MCU / "footprint.cpp", "-o", obj])
        log.append(f"[esp32] {pipe:8s} compiles, {text_size('xtensa-esp32-elf-size', obj)} B of code before linking libm")
    return log


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--work", default=str(ROOT / "build" / "mcu"))
    ap.add_argument("--esp32", action="store_true", help="fail if the ESP32 compiler is missing")
    args = ap.parse_args()
    work = Path(args.work)
    work.mkdir(parents=True, exist_ok=True)

    host = work / "parity-host"
    sh(["c++", "-std=c++20", "-O2", *WARN, f"-I{ROOT / 'include'}", MCU / "parity.cpp", "-o", host])
    host_text = sh([host])

    with ThreadPoolExecutor() as pool:
        jobs = [pool.submit(check_target, n, host_text, work) for n in TARGETS]
        if args.esp32 or shutil.which("xtensa-esp32-elf-g++"):
            jobs.append(pool.submit(check_esp32, work))
        failed = False
        for j in jobs:
            try:
                print("\n".join(j.result()))
            except (RuntimeError, OSError, subprocess.TimeoutExpired) as e:
                failed = True
                print(f"FAILED: {e}", file=sys.stderr)
    if failed:
        return 1
    print("validate_mcu.py: all checks passed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
