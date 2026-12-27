# Bio-DSP

Zero-allocation, real-time streaming DSP for ECG, EMG, and EEG. The same C++20 headers serve desktop (CLI, tests, Python `ctypes`) and microcontrollers. A thin C99 ABI wraps the filters and pipelines.

**Microcontroller status:** built for ESP32 and Arm Cortex-M in CI, with the unit tests passing on emulated Cortex-M4F and Cortex-M7. **Not yet run or timed on real hardware.** If you have a board, see [Microcontrollers](#microcontrollers).

Not a medical device: do not use it for diagnosis or patient monitoring.

License: MIT.

## Architecture

```
include/biodsp/     Header-only C++20 core (filters, ring buffers, ECG/EMG/EEG)
include/biodsp/biodsp_c.h
src/biodsp_c.cpp    C99 opaque handles (heap only at create/destroy)
apps/biodsp_cli.cpp CSV / synthetic streaming CLI
tests/              Unit tests, zero-allocation check, SciPy, MIT-BIH and microcontroller validation
examples/           Arduino sketch that times the pipelines on your board
bench/              C++ vs Python streaming latency and throughput
SPEC.md             API, math, tolerances, allocation invariants
AGENTS.md           Shared contract for Grok Build and Claude Code
```

Hot-path methods (`process`, `push`, `update`) do not allocate, throw, or use RTTI. Coefficient design runs at `configure()`. See `SPEC.md`.

Pipelines:

- **Filters:** Butterworth bandpass (SOS, SciPy order `N`) and 50/60 Hz notch (`iirnotch`, default `Q=30`).
- **ECG:** Pan-Tompkins (notch, 5–15 Hz bandpass, derivative, square, 150 ms MWI, adaptive thresholds, 200 ms refractory) plus BPM, RMSSD, and SDNN over a 32-interval RR buffer. On all 48 MIT-BIH Arrhythmia Database records: sensitivity 99.67 %, positive predictivity 99.81 % (`tests/validate_mitbih.py --all`; scoring rules in `SPEC.md` §6.1). Beats are reported about 200 ms after the R peak.
- **EMG:** notch, bandpass, full-wave rectification, 100 ms sliding RMS, onset/offset detector.
- **EEG:** sliding window with mean removal and Hann taper, in-place radix-2 FFT, absolute and relative delta/theta/alpha/beta/gamma power.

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


## C99 quick start

```c
#include <biodsp/biodsp_c.h>

biodsp_ecg* h = NULL;
biodsp_ecg_create(&h, 250.0, 1, 50.0);
biodsp_ecg_sample s;
biodsp_ecg_process(h, sample, &s);
biodsp_ecg_destroy(h);
```

The default rail is ±5.0, so set it when your input is in ADC counts or microvolts. Otherwise every large sample is flagged as saturated:

```c
biodsp_ecg_config cfg;
biodsp_ecg_config_init(&cfg, sizeof cfg);
cfg.fs = 360.0;
cfg.notch_hz = 60.0;
cfg.rail = 2047.0;
biodsp_ecg_create_with_config(&h, &cfg);
```

Python `ctypes` can load `libbiodsp.so` and call the same symbols.

After `cmake --install`, CMake projects can use `find_package(biodsp)` and link `biodsp::biodsp` (shared), `biodsp::biodsp_static` or `biodsp::biodsp_headers` (C++ only).

## Microcontrollers

Add `include/` to the include path and compile with C++20; `-fno-exceptions -fno-rtti` is supported. The C++ classes use no heap. The C API allocates once, in `*_create`.

Measured with `arm-none-eabi-g++` 13.2 for Cortex-M4F:

| Pipeline | RAM (object) | Stack, `process()` | Stack, `configure()` | Code (`-Os`) |
| --- | ---: | ---: | ---: | ---: |
| ECG | 25.7 KB | 0.4 KB | 2.3 KB | 27.5 KB |
| EMG | 33.9 KB | 0.2 KB | 2.3 KB | 24.2 KB |
| EEG, 128 samples | 20.2 KB | 3.3 KB | 0.1 KB | |
| EEG, 256 samples | 23.8 KB | 6.4 KB | 0.1 KB | 12.8 KB |
| EEG, 512 samples | 30.9 KB | 12.5 KB | 0.1 KB | |
| EEG, 1024 samples | 45.3 KB | 24.8 KB | 0.1 KB | |

(1 KB = 1000 bytes. Code includes the math functions each pipeline pulls in.)

- **Do not put a pipeline on the stack.** Make it global or `static`. Global pipelines have non-zero initial values, so their RAM size is also taken from flash.
- **Check the stack before using EEG.** A default 8 KB Arduino ESP32 loop task leaves little room for the 256-sample window and is too small for larger ones.
- **All arithmetic is `double`.** ESP32, ESP32-S3 and Cortex-M4F do it in software. Whether each pipeline keeps up on those chips is not yet measured.
- **Results match desktop** to within 1e-14 on emulated Cortex-M4F and Cortex-M7, with every R peak at the same sample. `tests/validate_mcu.py` checks this in CI.

### Have a board?

`examples/board_benchmark` times every pipeline with synthetic input, so no sensor is needed. From the repository root, for an ESP32:

```bash
arduino-cli compile --fqbn esp32:esp32:esp32 --build-property "compiler.cpp.extra_flags=-I$PWD/include" --upload --port /dev/ttyUSB0 examples/board_benchmark
```

Please paste the serial output into a **Board report** issue.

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
python3 tests/validate_mitbih.py --all   # downloads MIT-BIH from physionet.org
python3 tests/validate_mcu.py            # needs arm-none-eabi-g++ and qemu-system-arm
```

CLI:

```bash
./build/biodsp_cli ecg --fs 250 --synthetic --duration 8
./build/biodsp_cli emg --fs 1000 --input samples.csv
./build/biodsp_cli eeg --fs 256 --synthetic --window 256 --hop 128
./build/biodsp_cli filter --fs 250 --low 5 --high 15 --order 4 --input samples.csv
./build/biodsp_cli notch --fs 250 --freq 50 --input samples.csv
```

CSV input is one sample per line, or comma-separated rows such as `timestamp,value`. The last field is used unless `--column N` (0-based) is given. A header is skipped.

## Benchmarks

Measured on one desktop-class machine. These numbers say nothing about microcontroller speed.

- CPU: Intel Xeon Processor @ 2.10GHz, 4 vCPU, KVM guest
- OS: Linux 6.18.44 x86_64
- Compiler: g++ 13.3.0, Release
- Python: 3.13.18, NumPy 2.5.5, SciPy 1.18.1
- C++: 20,000 samples per pipeline after a 512-sample warm-up
- Python: sample-by-sample SciPy/NumPy streaming, 4,000 samples

C++ time per sample in ns, including about 30 ns to read the clock:

| Pipeline | p50 | p99 | Busy samples (p50) | Mean | Throughput (samples/s) |
| --- | ---: | ---: | ---: | ---: | ---: |
| ECG | 70 | 695 | 816 (each R peak) | 87 | 8,388,000 |
| EMG | 66 | 72 | none | 68 | 9,851,000 |
| EEG (256-pt FFT, hop 128) | 57 | 69 | 2,879 (each FFT hop) | 80 | 8,798,000 |

Size a real-time budget from the busy samples, not from p99: EEG hops are fewer than 1 % of samples, so p99 misses them. The slowest single samples took 12 to 15 µs, which on a shared virtual machine is mostly the operating system; `biodsp_bench` prints them as `max`.

Compared with Python:

| Pipeline | Python p50 (ns) | Python p99 (ns) | Python throughput (samples/s) | C++ / Python throughput |
| --- | ---: | ---: | ---: | ---: |
| ECG | 37,487 | 66,408 | 24,841 | 338× |
| EMG | 35,258 | 63,136 | 26,448 | 372× |
| EEG | 500 | 1,486 | 1,111,929 | 7.9× |

The comparison is not like for like. The Python loops are interpreter-bound, and the Python ECG loop covers filtering and integration only, not peak detection. The EEG gap is smaller because most of that time is spent inside NumPy.

Reproduce:

```bash
./build/biodsp_bench --json bench/results.json
python3 bench/bench_python.py --cpp-json bench/results.json --out bench/results_compare.json
```

## Agent docs

- `AGENTS.md` — structure, allocation rules, commands, PR checklist
- `CLAUDE.md` — points Claude Code at `AGENTS.md`
- `SPEC.md` — v1 numerical and API contract
