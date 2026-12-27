# Bio-DSP

Zero-allocation, real-time streaming DSP for ECG, EMG, and EEG. The same C++20 headers serve desktop (CLI, tests, Python `ctypes`) and microcontrollers. A thin C99 ABI wraps the filters and pipelines.

**Microcontroller status:** built for ESP32 and Arm Cortex-M in CI, with the unit tests passing on emulated Cortex-M4F and Cortex-M7. **Not yet run or timed on real hardware.** If you have a board, see [Microcontrollers](#microcontrollers).

Not a medical device: do not use it for diagnosis or patient monitoring.

License: MIT.

## Architecture

```
include/biodsp/     Header-only C++20 core (filters, ring buffers, ECG/EMG/EEG)
include/biodsp/biodsp_c.h
src/biodsp_c.cpp    C99 opaque handles (heap optional)
apps/biodsp_cli.cpp CSV / synthetic streaming CLI
tests/              Unit tests, zero-allocation check, SciPy, MIT-BIH and microcontroller validation
examples/           Arduino sketches: heart rate, and timing the pipelines on your board
bench/              C++ vs Python streaming latency and throughput
SPEC.md             API, math, tolerances, allocation invariants
AGENTS.md           Shared contract for Grok Build and Claude Code
```

Hot-path methods (`process`, `push`, `update`) do not allocate, throw, or use RTTI. Coefficient design runs at `configure()`. See `SPEC.md`.

Pipelines:

- **Filters:** Butterworth bandpass (SOS, SciPy order `N`) and 50/60 Hz notch (`iirnotch`, default `Q=30`).
- **ECG:** Pan-Tompkins (notch, 5–15 Hz bandpass, derivative, square, 150 ms MWI, adaptive thresholds, 200 ms refractory) plus BPM, RMSSD, and SDNN over a 32-interval RR buffer. On all 48 MIT-BIH Arrhythmia Database records: sensitivity 99.67 %, positive predictivity 99.81 % (`tests/validate_mitbih.py --all`; scoring rules in `SPEC.md` §6.1). Beats are reported about 200 ms after the R peak. `hrv()` gives RMSSD and SDNN without the intervals next to ectopic or misdetected beats: in MIT-BIH windows that contain ectopic beats, the median RMSSD error drops from 100 ms to 2.5 ms. Not suitable for atrial fibrillation; `hrv().irregular` warns when the rhythm is too uneven to trust these numbers (a hint, not a diagnosis). `quality()` rates from 0 to 1 how far recent beats can be trusted; with recorded noise added, the 0.5 threshold catches about 85 % of unreliable 10-second windows and passes about 93 % of reliable ones (`tests/validate_quality.py`).
- **EMG:** notch, bandpass, full-wave rectification, 100 ms sliding RMS, onset/offset detector.
- **EEG:** sliding window with mean removal and Hann taper, in-place radix-2 FFT, absolute and relative delta/theta/alpha/beta/gamma power. `MultiEegPipeline` does this for several channels at once in less memory (C++ only).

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
      const biodsp::EcgHrv v = ecg.hrv();  // without ectopic beats: v.rmssd_ms, v.nn_count, ...
      const double q = ecg.quality();      // below 0.5: do not rely on these beats
    }
  }
}
```

Several EEG channels sampled together:

```cpp
biodsp::MultiEegPipelineF<8> eeg;  // 8 channels, 256-sample window, float
biodsp::MultiEegConfig cfg;
cfg.fs = 256.0;
eeg.configure(cfg);

float frame[8] = {};               // one sample per channel
const auto& out = eeg.process(frame);
// out.bands[c].alpha_rel, out.artifacts[c], out.spectrum_ready[c]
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

Add `include/` to the include path and compile with C++20; `-fno-exceptions -fno-rtti` is supported. The C++ classes use no heap. The C API allocates once, in `*_create`, or not at all (see below).

Every pipeline comes in `double` (the default) and `float`:

```cpp
biodsp::EcgPipelineF ecg;       // same EcgConfig, float samples
biodsp::EegPipelineF<256> eeg;
```

**Use `float` on chips without a double-precision FPU**, such as ESP32, ESP32-S3 and Cortex-M4F. On all 48 MIT-BIH records it finds and misses exactly as many beats as `double`. `SPEC.md` §1.1 lists its accuracy limits.

**Set the highest sample rate you need** to save more memory. The defaults leave room for 2 kHz ECG and 4 kHz EMG and EEG:

```cpp
biodsp::BasicEcgPipeline<float, 250> ecg;   // up to 250 Hz
biodsp::BasicEmgPipeline<float, 1000> emg;
biodsp::EegPipelineF<256, 256> eeg;         // 256-sample window, up to 256 Hz
```

Results do not change. `configure()` returns `false` for a higher rate.

From C, handles can live in memory you provide:

```c
static BIODSP_STORAGE(ecg_mem, BIODSP_ECG_STORAGE_SIZE);

biodsp_ecg* h;
biodsp_ecg_config cfg;
biodsp_ecg_config_init(&cfg, sizeof cfg);
biodsp_ecg_create_in(&h, &ecg_mem, sizeof ecg_mem, &cfg);
```

These macros help here. Define them for `src/biodsp_c.cpp` and your own code alike:

- `BIODSP_C_NO_HEAP` removes the functions that allocate.
- `BIODSP_C_SINGLE_PRECISION` computes in `float`. The functions still take and return `double`.
- `BIODSP_C_ECG_MAX_FS`, `BIODSP_C_EMG_MAX_FS` and `BIODSP_C_EEG_MAX_FS` set the highest sample rate, for example `-DBIODSP_C_ECG_MAX_FS=250`.

Measured with `arm-none-eabi-g++` 13.2 for Cortex-M4F, shown as `double` / `float`:

| Pipeline | RAM (object) | Stack, `process()` | Instructions per sample | Worst sample |
| --- | ---: | ---: | ---: | ---: |
| ECG | 25.8 / 13.5 KB | 0.9 / 0.7 KB | 7,400 / 3,200 | 91,000 / 21,000 |
| ECG, `MaxFs` 250 | **5.5 / 3.3 KB** | 0.9 / 0.7 KB | 7,500 / 3,200 | 91,000 / 21,000 |
| EMG | 34.0 / 17.3 KB | 0.2 / 0.1 KB | 7,600 / 1,400 | 8,100 / 1,400 |
| EMG, `MaxFs` 1000 | **9.2 / 5.0 KB** | 0.2 / 0.1 KB | 7,700 / 1,400 | 8,100 / 1,500 |
| EEG, 128 samples | 18.9 / 9.7 KB | 3.3 / 1.7 KB | 5,600 / 1,200 | 312,000 / 18,000 |
| EEG, 256 samples | 21.2 / 11.0 KB | 6.4 / 3.1 KB | 6,200 / 1,200 | 706,000 / 37,000 |
| EEG, 256 samples, `MaxFs` 256 | **6.9 / 3.8 KB** | 6.4 / 3.1 KB | 6,200 / 1,200 | 706,000 / 37,000 |
| EEG, 512 samples | 25.8 / 13.5 KB | 12.6 / 6.2 KB | 6,600 / 1,300 | 1,586,000 / 84,000 |
| EEG, 1024 samples | 35.1 / 18.6 KB | 24.8 / 12.4 KB | 6,500 / 1,200 | 3,520,000 / 179,000 |
| 8 EEG channels, 256 samples (per frame) | 26.4 / 13.7 KB | 0.4 / 0.1 KB | 39,100 / 11,100 | 3,870,000 / 213,000 |
| 8 EEG channels, `spread_ffts` (per frame) | 26.4 / 13.7 KB | 0.4 / 0.1 KB | 38,500 / 11,100 | 986,000 / 61,000 |

1 KB = 1000 bytes. `configure()` needs up to 2.4 KB of stack. Code size with `-Os`, including math functions, is about 29 KB for ECG, 25 KB for EMG and 12 KB for EEG. Instruction counts come from an emulator. They are not timings: real chips take more than one cycle for many instructions.

- **Do not put a pipeline on the stack.** Make it global or `static`, or allocate it once at start-up. Static memory is limited on the original ESP32: `double` and `float` versions of all three pipelines together did not fit. Global pipelines have non-zero initial values, so their RAM size is also taken from flash.
- **Check the stack before using EEG.** A default Arduino ESP32 loop task has 8 KB. In `double`, that leaves little room for the 256-sample window and is too small for larger ones.
- **Speed on real chips is not yet measured**, in either type.
- **Results match desktop** to within 1e-14 (`float`: 1e-5) on emulated Cortex-M4F and Cortex-M7, with every R peak at the same sample. `tests/validate_mcu.py` checks this in CI.

### Arduino IDE

You need Espressif's **esp32** boards package, version 3 or later, because the library needs C++20.

1. Open the **Library Manager**, search for **Bio-DSP** and install it.
2. Open **File > Examples > Bio-DSP > heart_rate**. It runs without a sensor.

If the search does not find it, choose **Code > Download ZIP** on the GitHub page, then **Sketch > Include Library > Add .ZIP Library** in the Arduino IDE.

Sketches use `#include <BioDSP.h>`, or `<BioDSP_C.h>` for the C API.

### PlatformIO

The library is in the PlatformIO registry as `wfz/Bio-DSP`. It needs C++20, which most Arduino platforms do not turn on by default. For ESP32, use the [pioarduino](https://github.com/pioarduino/platform-espressif32) platform, which has Arduino core 3 or later:

```ini
[env:esp32dev]
platform = https://github.com/pioarduino/platform-espressif32/releases/download/stable/platform-espressif32.zip
board = esp32dev
framework = arduino
lib_deps = wfz/Bio-DSP@^1.2.1
```

For STM32:

```ini
[env:nucleo_f446re]
platform = ststm32
board = nucleo_f446re
framework = arduino
build_unflags = -std=gnu++17
build_flags = -std=gnu++20
lib_deps = wfz/Bio-DSP@^1.2.1
```

### Have a board?

`examples/board_benchmark` times every pipeline in both types with synthetic input, so no sensor is needed. From the repository root, for an ESP32:

```bash
arduino-cli compile --fqbn esp32:esp32:esp32 --library . --upload --port /dev/ttyUSB0 examples/board_benchmark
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
python3 tests/validate_quality.py        # same, plus recorded noise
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
| ECG | 68 | 777 | 995 (each R peak) | 86 | 8,420,000 |
| EMG | 64 | 67 | none | 66 | 10,212,000 |
| EEG (256-pt FFT, hop 128) | 41 | 48 | 2,823 (each FFT hop) | 64 | 10,291,000 |

Size a real-time budget from the busy samples, not from p99: EEG hops are fewer than 1 % of samples, so p99 misses them. The slowest single samples took 11 to 32 µs, which on a shared virtual machine is mostly the operating system; `biodsp_bench` prints them as `max`.

Compared with Python:

| Pipeline | Python p50 (ns) | Python p99 (ns) | Python throughput (samples/s) | C++ / Python throughput |
| --- | ---: | ---: | ---: | ---: |
| ECG | 35,461 | 74,050 | 26,173 | 322× |
| EMG | 35,387 | 73,499 | 26,273 | 389× |
| EEG | 498 | 1,595 | 1,131,680 | 9.1× |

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
- `CHANGELOG.md` — what changed in each release
