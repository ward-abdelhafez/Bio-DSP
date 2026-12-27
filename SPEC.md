# Bio-DSP v1 specification

This document is the v1 contract for the C++20 headers, the C99 ABI, filter/pipeline math, SciPy tolerances, and allocation invariants. If code and this file disagree, fix the code or update this file in the same change.

## 1. Goals

- Identical streaming results on desktop and MCU-class targets.
- Zero heap allocation on the per-sample hot path.
- Numerics that can be checked against SciPy/NumPy in CI.
- C++20 headers usable without the C wrapper; C99 ABI usable from C and Python `ctypes`.

Sample type: **`double`** (`float64`) in v1.

## 2. Allocation invariants

| Phase | Heap allowed? |
| --- | --- |
| C++ construction / `configure()` | No. All state is inline/`std::array`. Design uses stack arrays only. |
| C++ `process` / `push` / `update` | **No** |
| C `biodsp_*_create` / `destroy` | Yes (opaque handle) |
| C `biodsp_*_process` | **No** |
| CLI / tests / bench setup | Yes |

Hot-path methods are `noexcept`. Core headers must not require exceptions or RTTI.

Non-finite input (`NaN`/`Inf`):

1. Artifact detector raises `NonFinite`.
2. Pipelines substitute `0.0` for that sample before IIR/FFT state updates.
3. Filters still produce a finite output.

## 3. C++20 API (headers)

Umbrella: `#include <biodsp/biodsp.hpp>`

### 3.1 Ring buffer — `biodsp/ring_buffer.hpp`

```cpp
template <typename T, std::size_t Capacity>
class RingBuffer {
 public:
  static constexpr std::size_t capacity = Capacity;
  void clear() noexcept;
  bool push(const T& value) noexcept;      // false if full
  void push_overwrite(const T& value) noexcept;
  bool pop(T& out) noexcept;
  std::size_t size() const noexcept;
  bool empty() const noexcept;
  bool full() const noexcept;
  const T& operator[](std::size_t i) const noexcept; // 0 = oldest
};
```

`Capacity >= 1`. Indexing out of range is a caller bug; tests cover legal indices only.

### 3.2 Streaming statistics — `biodsp/stats.hpp`

Fixed window `W`:

- `push(x)` updates count, mean, min, max, RMS, and population variance over the last `min(n, W)` samples.
- Welford is **not** required; windowed sums of `x` and `x*x` in `double` are the v1 definition.
- `variance = max(0, E[x^2] - mean^2)`.

### 3.3 Biquad SOS — `biodsp/biquad.hpp`

Direct Form II Transposed, `a0 = 1`:

```
y  = b0*x + z1
z1 = b1*x - a1*y + z2
z2 = b2*x - a2*y
```

Cascade processes sections in order `0 .. n-1`. `reset()` zeros state.

### 3.4 Butterworth bandpass — `biodsp/filters.hpp`

`ButterworthBandpass::configure(fs, low_hz, high_hz, order)`:

- `order` is the **SciPy prototype order** `N` (`scipy.signal.butter(N, [low, high], btype='bandpass', fs=fs, output='sos')`).
- Valid `N`: `1..8`. Number of SOS sections = `N`. Analog prototype has `N` poles; bandpass transform yields `2N` poles.
- Constraints: `fs > 0`, `0 < low < high < fs/2`.
- Design (construction only):
  1. Analog Butterworth poles `p_k = exp(j * π * (2k + N + 1) / (2N))` for `k = 0..N-1` (left half-plane).
  2. Pre-warp: `Ω = 2 fs tan(π f / fs)` for each edge; `Ω0 = sqrt(Ω1 Ω2)`, `B = Ω2 - Ω1`.
  3. Lowpass-to-bandpass: each LP pole `p` maps to `(B/2) p ± sqrt(((B/2)p)^2 - Ω0^2)`. LP zeros at infinity become `N` zeros at `s = 0` and `N` zeros at infinity.
  4. Bilinear transform with `K = 2 fs`. Infinite zeros map to `z = -1`.
  5. Pair conjugate poles/zeros into SOS; normalize `a0 = 1`; apply gain on section 0.
- SOS **section order and intra-section zero pairing may differ from SciPy**. The cascade transfer function must match.
- `process(x)` returns the filtered sample.

Default general-purpose order: `N = 4`.

### 3.5 Notch — `biodsp/filters.hpp`

`NotchFilter::configure(fs, f0_hz, Q)` matches `scipy.signal.iirnotch(f0_hz, Q, fs)`:

```
w0 = 2 * f0 / fs                  # Nyquist-normalized
bw = w0 / Q
w0_rad = w0 * π
bw_rad = bw * π
beta = tan(bw_rad / 2)
gain = 1 / (1 + beta)
b = gain * [1, -2 cos(w0_rad), 1]
a = [1, -2 gain cos(w0_rad), 2 gain - 1]
```

Default `Q = 30`. `f0` is typically `50` or `60`.

Optional cascade helper: notch then bandpass, still zero-allocation.

### 3.6 Artifact detector — `biodsp/artifact.hpp`

Flags (bitmask):

| Flag | Value | Condition |
| --- | --- | --- |
| `None` | 0 | |
| `Saturation` | 1 | `|x| >= rail` (default rail `1.0e6` if unset; pipelines set modality defaults) |
| `Flatline` | 2 | window population std `<= flatline_eps` after the window is full (default eps `1e-9`) |
| `NonFinite` | 4 | `!isfinite(x)` |

`update(x)` returns the flags for the current sample. Flatline uses the streaming-stats window (default 0.5 s, at least 8 samples).

### 3.7 ECG pipeline — `biodsp/ecg.hpp`

Streaming Pan-Tompkins, per sample:

1. Artifact check on the raw sample; non-finite → `0`.
2. Optional 50/60 Hz notch (default **on**, `f0 = 50 Hz`, `Q = 30`).
3. Butterworth bandpass `5–15 Hz`, order `N = 2` (two SOS). If `fs` is too low for 15 Hz, high cut is clamped to `0.4 * fs`.
4. Derivative (Pan-Tompkins 5-point):

   `d[n] = (2 x[n] + x[n-1] − x[n-3] − 2 x[n-4]) / 8`

5. Squaring: `s[n] = d[n]^2`.
6. Moving-window integration, window `round(0.150 * fs)` samples, running sum / length.
7. Adaptive thresholding:
   - MWI local peak at `n-1` when `mwi[n-1] > mwi[n-2]` and `mwi[n-1] >= mwi[n]`.
   - Refractory: `round(0.200 * fs)` samples since last accepted R.
   - Learning: first `2.0 s`, track `mwi_max`. Then `SPKI = 0.25 * mwi_max`, `NPKI = 0.05 * mwi_max`.
   - `THRESHOLD1 = NPKI + 0.25 * (SPKI − NPKI)`, `THRESHOLD2 = 0.5 * THRESHOLD1`.
   - Peak `> THRESHOLD1` and outside refractory → QRS candidate.
   - Else peak updates `NPKI = 0.125 * peak + 0.875 * NPKI`.
   - On QRS: `SPKI = 0.125 * peak + 0.875 * SPKI`.
   - Searchback: if time since last QRS `> 1.66 * mean_RR` and a peak `> THRESHOLD2` exists, accept it.
8. R location: on QRS accept, search the **notch-filtered** history (or NaN-guarded raw if the notch is disabled) for the maximum of a 3-sample moving average in the last `round(0.200 * fs)` samples. That index is the reported R peak (compensates MWI/derivative/filter delay). Bandpass `argmax |bp|` is not used because the filtered crest can sit on the S wave.
9. RR interval stored in a ring of capacity **32**. Need `>= 2` RR for BPM, `>= 3` RR for RMSSD/SDNN.

Definitions (RR in milliseconds):

- `BPM = 60000 / mean(RR)`
- `RMSSD = sqrt(mean(diff(RR)^2))`
- `SDNN = sample standard deviation of RR` (`ddof = 1`)

`EcgPipeline::process(x)` returns:

```cpp
struct EcgSample {
  double filtered;     // bandpassed (after optional notch)
  double integrated;   // MWI
  bool r_peak;         // true on the sample where a peak is accepted
  std::int64_t r_index;// compensated R index, or -1
  double bpm, rmssd_ms, sdnn_ms;
  std::uint32_t artifacts;
  std::int64_t sample_index;
};
```

### 3.8 EMG pipeline — `biodsp/emg.hpp`

1. Artifact check; non-finite → `0`.
2. Optional notch (default on, 50 Hz).
3. Butterworth bandpass default `20–450 Hz`, order `N = 4`. High cut clamped to `0.45 * fs`; if `fs <= 50`, low cut becomes `0.05 * fs`.
4. Full-wave rectification: `|bp|`.
5. Sliding RMS envelope over `round(0.100 * fs)` samples: `sqrt(mean(rect^2))`.
6. Onset/offset:
   - Onset when envelope `>= threshold` for `>= onset_samples` consecutive samples (default `round(0.050 * fs)`).
   - Offset when envelope `< threshold` for `>= offset_samples` (default same).
   - Default threshold: `0.05` in the same units as the input (callers with µV-scale EMG must set this).

```cpp
struct EmgSample {
  double filtered;
  double rectified;
  double envelope;
  bool active;
  bool onset;   // rising edge of active
  bool offset;  // falling edge of active
  std::uint32_t artifacts;
};
```

### 3.9 EEG pipeline — `biodsp/eeg.hpp`

Template `EegPipeline<Window>` with `Window` power of two, `32..1024`. Default type alias uses `256`.

1. Artifact check; non-finite → `0`.
2. Push sample into a length-`Window` ring.
3. Every `hop` samples (default `Window/2`) once the window is full:
   - Copy oldest→newest into a work buffer.
   - Apply Hann: `w[i] = 0.5 * (1 - cos(2 π i / (Window - 1)))` (NumPy `hanning`).
   - In-place radix-2 FFT (unnormalized forward, NumPy `fft` sign convention).
   - One-sided power `P[k] = |X[k]|^2` (DC and Nyquist not doubled; interior bins not doubled either — band sums use rFFT bins `k = 0 .. Window/2`).
4. Band edges (Hz), bin `k` included when `k * fs / Window` is in `[lo, hi)` except the last band which uses `[lo, hi]`:

   | Band | Range |
   | --- | --- |
   | delta | 0.5–4 |
   | theta | 4–8 |
   | alpha | 8–13 |
   | beta | 13–30 |
   | gamma | 30–45 |

5. Absolute power = sum of `P[k]` in band. Relative = absolute / sum of absolute powers over `0.5–45 Hz` (0 if total is 0).

`process` returns the latest band powers and a `spectrum_ready` flag for that sample.

C API instantiates windows `128, 256, 512, 1024`.

### 3.10 Synthetic generators — `biodsp/synthetic.hpp`

Deterministic, allocation-free after construction:

- ECG: repeating PQRST as Gaussian bumps at a fixed BPM, optional baseline wander, white noise, and powerline sine. Ground-truth R indices are the R-gaussian centres.
- EMG: baseline noise plus band-limited burst (sum of tones 40–150 Hz) between configured onset/offset times.
- EEG: sum of sinusoids at 2, 6, 10, 20, 40 Hz plus small noise.

Used by the CLI `--synthetic` mode, tests, validation, and benchmarks.

## 4. C99 ABI

Header: `include/biodsp/biodsp_c.h`  
Implementation: `src/biodsp_c.cpp`  
Library: `libbiodsp.so` / `libbiodsp.a`

- Opaque handles, `biodsp_status` enum (`BIODSP_OK = 0`).
- Create functions allocate the C++ object; destroy frees it.
- `biodsp_*_process` is one sample in, one sample/struct out.
- Structs are standard-layout, `double` / `int32` / `int64` fields, suitable for `ctypes`.
- No C++ types in the header. Compiles as C99.

Handles:

- `biodsp_bandpass_*`
- `biodsp_notch_*`
- `biodsp_artifact_*`
- `biodsp_ecg_*`
- `biodsp_emg_*`
- `biodsp_eeg_*` (window argument)

## 5. CLI

`biodsp_cli <command> [options]`

Commands: `filter`, `notch`, `ecg`, `emg`, `eeg`.

Common options:

- `--fs <Hz>`
- `--input <path>` CSV, one sample per line (optional header skipped)
- `--synthetic` use the built-in generator
- `--duration <sec>` synthetic length
- `--output <path>` default stdout

ECG/EMG/EEG write a CSV header plus one row per sample (EEG repeats the latest band powers; `spectrum_ready` column marks updates).

## 6. Numerical tolerances vs SciPy / NumPy

Validation script: `tests/validate_scipy.py`. Fixed seeds. Signals are realistic synthetic ECG/EMG/EEG plus noise and 50/60 Hz interference.

| Check | Reference | Pass criterion |
| --- | --- | --- |
| Butterworth bandpass | `scipy.signal.butter` + `sosfilt` | max abs error `<= 1e-9` after skipping the first `fs` samples (filter settle) |
| Notch 50 and 60 Hz | `scipy.signal.iirnotch` + `lfilter` | max abs error `<= 1e-9` after `fs` settle samples |
| EMG RMS envelope | same bandpass + `numpy` sliding RMS of `|x|` | max abs error `<= 1e-8` after settle |
| EEG band powers | NumPy Hann + `rfft` with the bin rules in §3.9 | max abs `<= 1e-8` and relative `<= 1e-8` on absolute powers |
| ECG R-peak timing | generator ground truth | median `|dt| <= 20 ms`, detection rate `>= 0.95` on the clean+noise validation clip |
| ECG HR | `60000 / mean(RR_true)` | `|BPM - truth| <= 2` after lock |
| ECG RMSSD | RMSSD of ground-truth RR | `|RMSSD - truth| <= 5 ms` on the validation clip |

SOS coefficient arrays need not equal SciPy’s; time-domain output must.

## 7. Benchmarks

`bench/bench_streaming.cpp` measures C++ per-sample latency (p50/p99, ns) and throughput (samples/s) for ECG, EMG, and EEG.

`bench/bench_python.py` runs the same pipelines with SciPy/NumPy **sample-by-sample** streaming (IIR via `sosfilt` state / per-sample loop; EEG FFT each hop). Interpreter overhead is expected; the comparison is reported, not hidden.

README quotes the numbers from the machine that produced the PR, including CPU model and OS.

## 8. Version

v1.0.0. `biodsp::version()` and `biodsp_version()` return `"1.0.0"`.
