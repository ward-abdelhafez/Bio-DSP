# Bio-DSP

Zero-allocation, real-time streaming DSP for ECG, EMG, and EEG. The same C++20 headers run on desktop (CLI, tests, Python `ctypes`) and on MCU-class targets (ESP32 / Arduino / STM32). A thin C99 ABI wraps the filters and pipelines.

License: MIT.

## Architecture

```
include/biodsp/     Header-only C++20 core (filters, ring buffers, ECG/EMG/EEG)
include/biodsp/biodsp_c.h
src/biodsp_c.cpp    C99 opaque handles (heap only at create/destroy)
apps/biodsp_cli.cpp CSV / synthetic streaming CLI
tests/              Unit tests, zero-allocation check, SciPy validation
bench/              C++ vs Python streaming latency and throughput
SPEC.md             API, math, tolerances, allocation invariants
AGENTS.md           Shared contract for Grok Build and Claude Code
```

Hot-path methods (`process`, `push`, `update`) do not allocate, throw, or use RTTI. Coefficient design runs at `configure()`. See `SPEC.md`.

Pipelines:

- **Filters:** Butterworth bandpass (SOS, SciPy order `N`) and 50/60 Hz notch (`iirnotch`, default `Q=30`).
- **ECG:** Pan-Tompkins (notch, 5–15 Hz bandpass, derivative, square, 150 ms MWI, adaptive thresholds, 200 ms refractory) plus BPM, RMSSD, and SDNN over a 32-interval RR buffer.
- **EMG:** notch, bandpass, full-wave rectification, 100 ms sliding RMS, onset/offset detector.
- **EEG:** sliding Hann window, in-place radix-2 FFT, absolute and relative delta/theta/alpha/beta/gamma power.

## C++20 quick start

```cpp
#include <biodsp/biodsp.hpp>

int main() {
  biodsp::EcgPipeline ecg;
  biodsp::EcgConfig cfg;
  cfg.fs = 250.0;
  cfg.notch_hz = 50.0;
  ecg.configure(cfg);

  biodsp::SyntheticEcg gen;
  biodsp::SyntheticEcgConfig sc;
  sc.fs = 250.0;
  gen.configure(sc);

  for (int i = 0; i < 2500; ++i) {
    const biodsp::EcgSample s = ecg.process(gen.next());
    if (s.r_peak) {
      // s.r_index, s.bpm, s.rmssd_ms, s.sdnn_ms
    }
  }
}
```

```cpp
biodsp::ButterworthBandpass bp;
bp.configure(250.0, 5.0, 15.0, 4);
double y = bp.process(x);

biodsp::EmgPipeline emg;
biodsp::EmgConfig ec;
ec.fs = 1000.0;
ec.threshold = 0.08;
emg.configure(ec);

biodsp::EegPipeline<256> eeg;
biodsp::EegConfig gc;
gc.fs = 256.0;
eeg.configure(gc);
```

MCU projects can add `include/` and compile with `-std=c++20 -fno-exceptions -fno-rtti`.

## C99 quick start

```c
#include <biodsp/biodsp_c.h>

biodsp_ecg* h = NULL;
biodsp_ecg_create(&h, 250.0, 1, 50.0);
biodsp_ecg_sample s;
biodsp_ecg_process(h, sample, &s);
biodsp_ecg_destroy(h);
```

Python `ctypes` can load `libbiodsp.so` and call the same symbols.

## Build and test

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DBIODSP_WARNINGS_AS_ERRORS=ON
cmake --build build -j
ctest --test-dir build --output-on-failure

cmake -S . -B build-san -DCMAKE_BUILD_TYPE=Debug -DBIODSP_SANITIZE=ON
cmake --build build-san -j
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 \
  ctest --test-dir build-san --output-on-failure

python3 -m pip install -r requirements.txt
python3 tests/validate_scipy.py --cli build/biodsp_cli --lib build/libbiodsp.so
```

CLI:

```bash
./build/biodsp_cli ecg --fs 250 --synthetic --duration 8
./build/biodsp_cli emg --fs 1000 --input samples.csv
./build/biodsp_cli eeg --fs 256 --synthetic --window 256 --hop 128
./build/biodsp_cli filter --fs 250 --low 5 --high 15 --order 4 --input samples.csv
./build/biodsp_cli notch --fs 250 --freq 50 --input samples.csv
```

CSV input is one sample per line (an optional header is skipped).

## Benchmarks

Measured on this v1 bring-up machine:

- CPU: Intel Xeon Processor, 4 vCPU, KVM guest
- OS: Linux 6.12.120 x86_64
- Compiler: g++ 13.3.0, Release
- Python: 3.12.3, NumPy 2.5.5, SciPy 1.18.1
- C++: 20,000 samples per pipeline after a 512-sample warm-up
- Python: sample-by-sample SciPy/NumPy streaming, 4,000 samples

| Pipeline | C++ p50 (ns/sample) | C++ p99 (ns/sample) | C++ throughput (samples/s) | Python p50 (ns/sample) | Python p99 (ns/sample) | Python throughput (samples/s) | C++ / Python throughput |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| ECG | 55 | 107 | 11,087,500 | 31,955 | 46,417 | 30,220 | 367× |
| EMG | 66 | 68 | 10,269,400 | 32,100 | 42,927 | 30,522 | 336× |
| EEG (256-pt FFT, hop 128) | 50 | 53 | 9,983,810 | 531 | 761 | 1,211,249 | 8.2× |

EEG C++ p50/p99 stay near the per-sample path; the FFT hop shows up in the mean (~68 ns/sample). Python IIR loops are interpreter-bound; the EEG Python path spends most of its time in NumPy FFT on hop samples, so the gap is smaller.

Reproduce:

```bash
./build/biodsp_bench --json bench/results.json
python3 bench/bench_python.py --cpp-json bench/results.json --out bench/results_compare.json
```

## Agent docs

- `AGENTS.md` — structure, allocation rules, commands, PR checklist
- `CLAUDE.md` — points Claude Code at `AGENTS.md`
- `SPEC.md` — v1 numerical and API contract
