# Bio-DSP agent contract

This file is the shared contract for every coding agent working in this repository (Grok Build, Anthropic Claude Code, and humans). `CLAUDE.md` points here. Do not invent a second set of rules.

## What this repo is

`Bio-DSP` is an MIT-licensed, **header-only C++20** streaming DSP library with a **thin C99 ABI**, a CSV/synthetic CLI, unit tests, SciPy validation, and C++ vs Python benchmarks. It targets the same numerics on desktop and on resource-constrained MCUs (ESP32 / Arduino / STM32). MCU support is built and emulated in CI but not yet timed on hardware; do not claim otherwise.

v1 pipelines: ECG (Pan-Tompkins + HR/HRV), EMG (envelope + onset), EEG (sliding FFT band powers).

## Repository structure

```
include/biodsp/     Header-only C++20 core (hot path lives here)
include/biodsp/biodsp_c.h
src/biodsp_c.cpp    C99 opaque-handle wrappers (allocation allowed only in *_create/destroy)
apps/biodsp_cli.cpp Streaming CLI
tests/              Unit tests, zero-allocation test, tests/validate_*.py
tests/mcu/          Bare-metal Cortex-M startup, parity and code-size programs for QEMU
examples/           Arduino sketches: heart rate, and timing the pipelines on a board
src/BioDSP*.h       Entry headers for the Arduino IDE
library.properties  Arduino package; library.json is the PlatformIO one
bench/              C++ and Python streaming benchmarks
SPEC.md             API, math, tolerances, allocation invariants
AGENTS.md           This contract
CLAUDE.md           Claude Code pointer to this contract
.github/workflows/ci.yml
```

Do not add a web app, package manager lockfile requirement, or runtime heap in the streaming core.

## Zero-allocation / real-time determinism rules

These are **hard invariants**. A PR that violates them is not mergeable.

1. After an object is constructed, the streaming hot path **must not allocate**:
   - Methods: `process()`, `push()`, `update()`, `process_sample()`, C `*_process()`.
   - Forbidden in those methods: `new`, `new[]`, `malloc`, `calloc`, `realloc`, `std::vector` growth, `std::string` growth, `std::function`, iostream, locale, `std::make_unique` / `shared_ptr`.
2. All streaming state is **fixed-capacity** and owned by the object (`std::array`, ring buffers, SOS state). Capacity is a compile-time constant or set at construction and never grown.
3. Hot-path methods are `noexcept`. Core headers must compile with `-fno-exceptions -fno-rtti`. Do not throw from core headers. Report configuration errors with `bool` / status codes.
4. No RTTI (`dynamic_cast`, `typeid`) in core headers.
5. Coefficient design (Butterworth SOS, notch, Hann, twiddles) runs at **construction / `configure()`**, never per sample.
6. The default sample type is IEEE-754 `double`; SciPy tolerances assume it. Streaming classes are templates that also accept `float`. Keep the unsuffixed names `double`, write constants as `T(...)`, and compile with `-Wdouble-promotion`: the only `double` arithmetic allowed per sample in a `float` pipeline is the window sums in `window.hpp`.
7. Guard every sample with `is_usable()` / `usable_or_zero()`, not `std::isfinite` (which `-ffast-math` removes): NaN, Inf and corrupt huge values must not poison IIR state. Replace non-finite input with `0` after raising the artifact flag, or skip the IIR update and emit `0`. Follow `SPEC.md`.
8. The dedicated test `biodsp_zero_alloc` overrides global `operator new` and asserts **zero** allocations across streaming loops. If you add a pipeline, extend that test.
9. C API `*_create` / `*_destroy` may allocate. C `*_create_in` and `*_process` must not. If a handle outgrows its `BIODSP_*_STORAGE_SIZE`, raise the constant in both precisions.
10. No hidden global mutable DSP state. Each filter/pipeline instance is independent.

## Build, test, sanitizer commands

```bash
# Release build, warnings as errors
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBIODSP_WARNINGS_AS_ERRORS=ON
cmake --build build -j
ctest --test-dir build --output-on-failure
# Includes the C99 ABI executable `biodsp_c99`.

# ASan + UBSan
cmake -S . -B build-san -DCMAKE_BUILD_TYPE=Debug -DBIODSP_SANITIZE=ON -DBIODSP_WARNINGS_AS_ERRORS=ON
cmake --build build-san -j
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1:print_stacktrace=1 \
  ctest --test-dir build-san --output-on-failure

# Numerical validation against SciPy / NumPy
python3 -m pip install -r requirements.txt
python3 tests/validate_scipy.py --cli build/biodsp_cli --lib build/libbiodsp.so

# ECG detection on MIT-BIH (downloads records from physionet.org on first use)
python3 tests/validate_mitbih.py          # CI subset
python3 tests/validate_mitbih.py --all    # all 48 records; run when the detector changes
python3 tests/validate_mitbih.py --all --float
python3 tests/validate_mitbih.py --all --max-fs  # storage cut to 360 Hz, same score
python3 tests/validate_quality.py --all  # when the detector or quality() changes

# Cortex-M build, unit tests in QEMU, and comparison with desktop
# (Debian/Ubuntu: gcc-arm-none-eabi libstdc++-arm-none-eabi-newlib qemu-system-arm)
python3 tests/validate_mcu.py

# Installed package used from a C-only project
cmake --install build --prefix "$PWD/build/prefix"
cmake -S tests/install_consumer -B build/consumer -DCMAKE_PREFIX_PATH="$PWD/build/prefix"
cmake --build build/consumer && ctest --test-dir build/consumer

# Benchmarks
./build/biodsp_bench --json bench/results.json
python3 bench/bench_python.py --cpp-json bench/results.json --out bench/results_compare.json
```

CLI smoke:

```bash
./build/biodsp_cli ecg --fs 250 --synthetic --duration 8
./build/biodsp_cli emg --fs 1000 --synthetic --duration 4
./build/biodsp_cli eeg --fs 256 --synthetic --duration 4 --window 256
```

Required flags for every C++ target: `-Wall -Wextra -Wpedantic`. CI also passes `-Werror`.

## Coding conventions

- C++20, no compiler extensions (`-std=c++20`). Headers use `#pragma once`.
- Namespace: `biodsp`. C symbols: `biodsp_*`.
- Prefer `std::array`, `std::size_t`, explicit `static_cast`. No `using namespace` in headers.
- Keep functions small. Put math in headers so MCU projects can include `include/` only.
- Public methods that can fail configuration return `bool` and leave the object in a safe bypass/reset state.
- Comments explain **why** (delay compensation, pairing, tolerance), not what the next line does.
- Tests are a single lightweight harness in `tests/harness.hpp` (no GoogleTest dependency).
- Python uses NumPy/SciPy only. Keep scripts deterministic (`numpy` Generator with a fixed seed).
- Do not commit `build/`, binaries, or benchmark JSON unless a human asks.

## Numerical contract

`SPEC.md` is authoritative. Summary:

- Butterworth bandpass SOS matches `scipy.signal.butter(..., output='sos')` in frequency response; time-domain max abs error vs `sosfilt` after a short settle is `<= 1e-9` on `float64` test signals of amplitude ~1.
- Notch matches `scipy.signal.iirnotch` with the same bound.
- EEG Hann + radix-2 FFT band powers match the definition in `SPEC.md` within `1e-8` relative+absolute.
- ECG R-peak times on clean synthetic ECG: median absolute error `<= 20 ms` after delay compensation; HR within `2 BPM` once locked; RMSSD within `5 ms` on the validation recording.
- ECG detection on MIT-BIH meets the limits in `SPEC.md` §6.1. Synthetic ECG alone is not evidence that a detector change is good.

If you change filter math, update `SPEC.md` **and** `tests/validate_scipy.py` in the same PR.

## PR checklist

Copy this into the PR body and tick every item:

- [ ] `SPEC.md` still matches the code (API, math, tolerances, allocation)
- [ ] Hot path remains zero-allocation (`biodsp_zero_alloc` updated if a pipeline was added)
- [ ] Core headers still avoid exceptions and RTTI
- [ ] Release build: `cmake --build build` with `-Wall -Wextra -Wpedantic` (and `-Werror` in CI)
- [ ] `ctest` passes in Release
- [ ] `ctest` passes under ASan + UBSan with zero sanitizer reports
- [ ] `python3 tests/validate_scipy.py` passes
- [ ] `python3 tests/validate_mcu.py` passes; README size table updated if object, stack or code size changed
- [ ] ECG detector changed: `python3 tests/validate_mitbih.py --all` passes, results in the PR body
- [ ] Benchmarks still run (`biodsp_bench` and `bench/bench_python.py`)
- [ ] README benchmark table updated if performance-facing code changed
- [ ] No secrets, no generated `build/` artifacts

## Arduino and PlatformIO packaging

- The Arduino IDE only puts `src/` on the include path. Headers in `include/biodsp/` therefore include each other by file name (`"types.hpp"`), never as `"biodsp/types.hpp"`, and `src/biodsp_c.cpp` uses `"../include/biodsp/..."`.
- Keep the version the same in every file that `tests/check_versions.cmake` reads.
- After a release is tagged, the Arduino Library Manager picks up the tag by itself. PlatformIO does not: the maintainer runs `pio pkg publish <checkout of the tag> --type library`.

## CI before merging

- Every job in the `CI` workflow must pass.
- `macOS Apple Silicon` runs in its own workflow because GitHub is often short of those machines. If the job was cancelled without getting a machine ("not acquired by Runner"), the PR may be merged. If it ran and failed, fix the cause first.

## Out of scope for drive-by changes

- Do not add heap-backed “convenience” containers to the core.
- Do not replace SOS IIR with `filtfilt` (non-causal; not real-time).
- Do not make the CLI the source of truth for DSP; the headers are.
- Do not weaken sanitizers or tolerances to make CI green. Fix the bug.
