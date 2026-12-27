# Bio-DSP v1 specification

This document is the v1 contract for the C++20 headers, the C99 ABI, filter/pipeline math, SciPy tolerances, and allocation invariants. If code and this file disagree, fix the code or update this file in the same change.

## 1. Goals

- The same streaming results on desktop and MCU-class targets, within the limits in §6.2.
- Zero heap allocation on the per-sample hot path.
- Numerics that can be checked against SciPy/NumPy in CI.
- C++20 headers usable without the C wrapper; C99 ABI usable from C and Python `ctypes`.

### 1.1 Sample type

The default sample type is **`double`**, and every v1.0 name (`EcgPipeline`, `EegPipeline<256>`, `ButterworthBandpass`, ...) still means `double`, with unchanged results. The C API takes and returns `double`; it can be built to compute in `float` (§4.1).

`float` is available for chips without a double-precision FPU: `EcgPipelineF`, `EmgPipelineF`, `EegPipelineF<Window>`, or `Basic*<float>` for the filters. In a `float` pipeline:

- filters, FFT, delay lines, thresholds and outputs are `float`;
- coefficients are designed in `double` at `configure()` and then rounded;
- window sums (moving mean and flatline variance) and per-beat RR/HRV arithmetic stay `double`;
- the usable input range (§2) is the same.

Limits on `float`, checked by `tests/test_float.cpp` against `double` on the same input: identical R indices, beat flags and artifact flags on synthetic ECG from 125 Hz to 2 kHz, RMSSD within `1e-3 ms`, EMG envelope within `1e-5`, relative EEG band powers within `1e-5`. On MIT-BIH, `float` must meet the same limits as `double` (§6.1).

Error grows as the passband edge gets low relative to `fs`: about `1e-5` at 5–15 Hz and 360 Hz, but about `6e-4` for a 0.5–40 Hz, `N = 4` bandpass at 1 kHz (input amplitude ~1). Use `double` for such filters when that matters.

Results are reproducible bit for bit only for the same machine code. Where the compiler may fuse multiply-adds (for example `-march=x86-64-v3`, Cortex-M7), even two pipelines in one program can differ in the last bits; build with `-ffp-contract=off` if that matters.

### 1.2 Highest sample rate (`MaxFs`)

The pipelines store fixed lengths of time, so their size depends on the highest sample rate they accept. That is a template parameter, a whole number of Hz:

| Type | Default `MaxFs` | Allowed `MaxFs` |
| --- | ---: | ---: |
| `BasicEcgPipeline<T, MaxFs>` | 2000 | 50–2000 |
| `BasicEmgPipeline<T, MaxFs>` | 4096 (`fs` still at most 4000) | 50–4096 |
| `EegPipeline<Window, T, MaxFs>`, `EegPipelineF<Window, MaxFs>` | 4096 | 1 or more |
| `MultiEegPipeline<Channels, Window, T, MaxFs>` (§3.9.1) | `2 * Window` | 1 or more |

- `configure()` returns `false` when `fs > MaxFs`.
- The EMG RMS window can hold `MaxFs / 2` samples (rounded up). `configure()` returns `false` for a longer one.
- `MaxFs` changes nothing else: results are the same as with the default, bit for bit where the compiler does not fuse multiply-adds (§1.1).
- `EcgPipeline`, `EmgPipeline`, `EegPipeline<Window>` and their `F` versions use the defaults.
- The C API sets it with macros (§4.1).

## 2. Allocation invariants

| Phase | Heap allowed? |
| --- | --- |
| C++ construction / `configure()` | No. All state is inline/`std::array`. Design uses stack arrays only. |
| C++ `process` / `push` / `update` | **No** |
| C `biodsp_*_create` / `destroy` | Yes (opaque handle) |
| C `biodsp_*_process` | **No** |
| CLI / tests / bench setup | Yes |

Hot-path methods are `noexcept`. Core headers must not require exceptions or RTTI.

Unusable input (`NaN`, `Inf`, or `|x| > 2^32`, the range of a 32-bit ADC):

1. Artifact detector raises `NonFinite`.
2. Pipelines substitute `0.0` for that sample before IIR/FFT state updates.
3. Filters still produce a finite output.
4. The test inspects the bits of the sample (`is_usable`), so it also works under `-ffast-math`. The numerical tolerances in this document are not guaranteed under that flag.

One accepted sample, however large, has no lasting effect: filter state decays, and running sums are rebuilt within two windows (§3.2).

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
- `min` and `max` are provided by `StreamingStats` only.
- Sums are taken about a reference sample `r` from the signal: `d = x − r`, `variance = max(0, E[d^2] − E[d]^2)`, `mean = r + E[d]`. A large offset therefore does not cancel the variance to rounding noise.
- Running sums are replaced every `W` samples by sums accumulated from scratch. Cost stays O(1) per sample, and rounding error left by a large sample is gone after at most `2W` samples.
- `MovingMean` (ECG integration, EMG envelope) is the mean alone, rebuilt in the same way.

### 3.3 Biquad SOS — `biodsp/biquad.hpp`

Direct Form II Transposed, `a0 = 1`:

```
y  = b0*x + z1
z1 = b1*x - a1*y + z2
z2 = b2*x - a2*y
```

Cascade processes sections in order `0 .. n-1`. `reset()` zeros state.

When `|z1| + |z2| < 1e-30`, both are set to zero, so that silence does not run the filter in slow subnormal arithmetic.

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
- Configuration rejects NaN, Inf and values outside the usable magnitude range (`is_usable`).
- If `configure` fails, the object bypasses: `ready()` is false and `process` returns the guarded input. A failed reconfigure does not keep the previous coefficients.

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

Default `Q = 30`. `f0` is typically `50` or `60`. `fs`, `f0` and `Q` must be usable finite values; `fs = Inf` is rejected. If `configure` fails, `process` bypasses.

Optional cascade helper: notch then bandpass, still zero-allocation.

### 3.6 Artifact detector — `biodsp/artifact.hpp`

Flags (bitmask):

| Flag | Value | Condition |
| --- | --- | --- |
| `None` | 0 | |
| `Saturation` | 1 | `|x| >= rail` (default rail `1.0e6` if unset; pipelines set modality defaults) |
| `Flatline` | 2 | window population std `<= flatline_eps` after the window is full (default eps `1e-9`). For a signal that becomes stuck at any level, set within two windows |
| `NonFinite` | 4 | `NaN`, `Inf`, or `|x| > 2^32` |

`update(x)` returns the flags for the current sample. Flatline uses the streaming-stats window (default 0.5 s, at least 8 samples).

### 3.7 ECG pipeline — `biodsp/ecg.hpp`

Streaming Pan-Tompkins, per sample:

1. Artifact check on the raw sample. The first usable sample (§2) is taken as the electrode/ADC offset and subtracted from all input; unusable samples → `0` after offset removal. `filtered` therefore equals the filter output of `x − x[0]`.
2. Optional 50/60 Hz notch (default **on**, `f0 = 50 Hz`, `Q = 30`). When the notch is enabled, `notch_hz` and `notch_q` must be usable, finite, and strictly positive. If `notch_hz >= fs/2`, `configure()` still succeeds, the notch is skipped, and `notch_active()` returns false. Otherwise the notch runs for any `0 < f0 < fs/2`, including 60 Hz at `fs = 128`. Default configs therefore succeed at `fs = 50, 100, 120, 128`.
3. Butterworth bandpass `5–15 Hz`, order `N = 2` (two SOS). If `fs` is too low for 15 Hz, high cut is clamped to `0.4 * fs`.
4. Derivative (Pan-Tompkins 5-point):

   `d[n] = (2 x[n] + x[n-1] − x[n-3] − 2 x[n-4]) / 8`

5. Squaring: `s[n] = d[n]^2`.
6. Moving-window integration (MWI), window `round(0.150 * fs)` samples, running sum / length.
7. Peak picking and adaptive thresholding:
   - Refractory `R = round(0.200 * fs)` samples.
   - An MWI maximum becomes a **peak** once the MWI has fallen to half its height, or `R` samples have passed without a higher value. Ripples on one QRS plateau are thus a single peak. Its slope is `max |d|` over the 150 ms ending at the peak.
   - Learning: over the first `2.0 s`, `m = max(MWI)`; then `SPKI = 0.5 m`, `NPKI = 0.05 m`. If `m = 0`, learning repeats. No beats are reported while learning.
   - `THRESHOLD1 = NPKI + 0.25 * (SPKI − NPKI)`, `THRESHOLD2 = 0.5 * THRESHOLD1`.
   - Same beat: a peak whose MWI index **or** R index is within `R` of the last QRS is discarded and updates nothing.
   - T wave: a peak within `360 ms` of the last QRS (MWI index) whose slope is below half that QRS's slope is a noise peak and never a searchback candidate.
   - Any other peak `> THRESHOLD1` is a QRS: `SPKI += 0.125 * (min(peak, 4 SPKI) − SPKI)`. The clamp bounds the effect of a single artifact.
   - Remaining peaks are noise: `NPKI += 0.125 * (min(peak, SPKI) − NPKI)`. The highest since the last QRS (T waves excluded) is the searchback candidate.
   - Searchback, evaluated every sample: if the time since the last QRS exceeds `1.66 * mean_RR` and the candidate is `> THRESHOLD2`, accept it with gain `0.25` in place of `0.125`. The reported R is the candidate's own.
   - Silence: after `4 s` without a QRS, `SPKI` and `NPKI` halve, and again every further second, until a QRS is accepted.
   - Lead off: once the `Flatline` flag has been set for `1.5 s`, the filters and detector are held in reset (`filtered = integrated = 0`). When the signal returns, the offset is taken afresh and learning restarts. BPM/HRV values are held.
8. R location, for a peak at MWI index `p`: over the notch-filtered trace (offset-removed input if the notch is off) in `[p − R, p]`, take a 3-sample moving average and subtract the window mean. R is the maximum, unless the minimum is more than `1.25` times larger in magnitude (inverted lead, negative QRS), in which case R is the minimum. Bandpass `argmax |bp|` is not used because the filtered crest can sit on the S wave.
9. RR interval stored in a ring of capacity **32**. Need `>= 2` RR for BPM, `>= 3` RR for RMSSD/SDNN. An interval is not stored if it is longer than `4 s` or spans a lead-off period.

Guarantees: `r_index` is strictly increasing, by at least `R` samples. A beat is reported when its MWI peak is confirmed, typically about 200 ms after R; a searchback beat is reported later. `r_index`, not the reporting sample, is the beat time.

Limitations: with an attached lead that carries only noise (asystole), the silence rule eventually lowers the thresholds to the noise and false beats appear (about 10 s at 40 dB SNR). `quality()` (§3.7.2) reads below 0.5 on such beats. `rmssd_ms` and `sdnn_ms` include intervals next to ectopic beats; `hrv()` (§3.7.1) does not.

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

#### 3.7.1 HRV without ectopic beats — `biodsp/hrv.hpp`

`EcgPipeline::hrv()` returns statistics over the same 32 stored intervals, leaving out those next to an ectopic, missed or extra beat. It is computed on call, allocates nothing, and changes only when a beat is reported. The per-sample fields above are unchanged from v1.0.

For interval `i`, `m_i` is the median of the up to nine intervals from `i − 4` to `i + 4`, and `e_i = RR_i / m_i − 1`. Rejected are:

- any interval with `|e_i| > 0.25`;
- both intervals of an early beat and its pause: `e_i < −0.12`, `e_{i+1} > 0.06`, `|e_i + e_{i+1}| < 0.15`, and `|e_{i−1}| < 0.06` (breathing changes RR gradually).

`mean_nn_ms` and `sdnn_ms` use the intervals kept and need at least 3. `rmssd_ms` uses successive differences where both intervals are kept and no gap lies between them (lead off, or an interval over `4 s`), and needs at least 2. Values are 0 below these minimums. `irregularity_bpm` is the median of `|60000/RR_i − 60000/RR_{i−1}|` over all pairs without a gap between them; it is 0 below 8 such pairs. `irregular` is `irregularity_bpm > 6` (`kHrvIrregularBpm`): the rhythm is too uneven for the other fields to be trusted. The median ignores a few ectopic beats. Rate is used instead of RR because RR varies less in fast atrial fibrillation (Linker 2016, [PMC4860074](https://pmc.ncbi.nlm.nih.gov/articles/PMC4860074/)). It is a hint about these numbers, not a rhythm diagnosis, and it can change from beat to beat: an app that wants a steady message should keep it for a while.

`rr_count`, `nn_count` and `nn_pairs` report how much data was used; short-term estimates need more than the minimum.

Limitations: the rule sees only RR intervals. In atrial fibrillation it rejects genuine intervals and reports too little variability, so do not show HRV while `irregular` is set. The per-sample `rmssd_ms` is no substitute: in flagged MIT-BIH windows its median error is smaller in atrial fibrillation (31 against 73 ms) but much larger with frequent ectopic beats (214 against 29 ms), and the flag does not tell the two apart. The flag misses most atrial flutter (often regular), and it also fires for bigeminy, frequent ectopic beats, false detections in noise, and sometimes strong breathing-related variation. Measured once during design with the `float` pipeline on 3 h each of 18 MIT-BIH Atrial Fibrillation Database records, it was set in 98 % of windows in atrial fibrillation and 14 % of windows in other rhythms, most of those in a few records. On healthy people (MIT-BIH Normal Sinus Rhythm Database and Fantasia, annotated beats) it was set about 1 % of the time. A premature beat within 12 % of the usual interval is not recognised.

#### 3.7.2 Signal quality

`EcgPipeline::quality()` returns a value from 0 (unusable) to 1 (clean) that says how far the recent beats can be trusted. It is computed on call and does not affect detection.

For each reported beat:

- **match**: the notch-filtered trace is sampled at 17 points over `R ± 100 ms`, made zero-mean and unit-energy, and correlated with the previous 4 beats. The highest correlation counts (at least 0), so alternating beat shapes still match.
- **quiet**: the fraction of samples since the previous beat was reported with `MWI <= 0.1 * SPKI`.

`quality = 1 / (1 + exp(−(−12 + 8 * mean(match) + 10.5 * mean(quiet))))`, with means over up to 8 beats. It is 0 while learning, before 3 beats, after `4 s` without a beat, and during lead off (§3.7).

The coefficients are a logistic fit to 10 s windows of 22 MIT-BIH records, clean and with recorded noise added, where a window is good if missed plus false beats are at most 10 % of its beats. On 22 other records the area under the ROC curve was 0.957. Values follow the share of good windows in that mix of signals; they are not a calibrated probability for other devices or noise.

Limitations: quality is judged from detected beats, so it lags by several beats. Frequent beats of many different shapes read as poor quality although detection is right. RR regularity is deliberately not used, so an irregular rhythm alone does not lower it. It is not a diagnostic measure.

### 3.8 EMG pipeline — `biodsp/emg.hpp`

1. Artifact check; unusable samples (§2) → `0`.
2. Optional notch (default on, 50 Hz). Same Nyquist skip and parameter checks as ECG. `notch_active()` reports whether it is running. Negative `rms_window_s`, `onset_s` or `offset_s` are rejected before any `llround`.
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

1. Artifact check; unusable samples (§2) → `0`.
2. Push sample into a ring that holds `Window` samples, or 0.5 s at `MaxFs` if that is longer. The flatline check uses the same ring.
3. Every `hop` samples (default `Window/2`) once the window is full:
   - Copy oldest→newest into a work buffer and subtract its mean, so that electrode DC does not leak into delta through the window's main lobe.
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

#### 3.9.1 Several channels — `biodsp/multi_eeg.hpp`

`MultiEegPipeline<Channels, Window, T, MaxFs>` (`MultiEegPipelineF<Channels, Window, MaxFs>` for `float`). `MaxFs` defaults to `2 * Window`; `Window` has the same limits as above.

- `process()` takes one frame: a `std::span<const T, Channels>` with one sample per channel, taken at the same instant. All channels share one `MultiEegConfig` (`fs`, `hop`, `rail`, `flatline_eps`, `spread_ffts`).
- It returns a reference to `bands[c]`, `artifacts[c]`, `spectrum_ready[c]` and `sample_index`. The referenced result is valid until the next call to `process()`, `reset()` or `configure()`.
- Each channel gives what its own `EegPipeline` would: identical artifact flags and spectrum timing, and band powers within `1e-13` (`double`) or `1e-5` (`float`) of the channel's total power. `tests/test_multi_eeg.cpp` checks this.
- Channels `2p` and `2p + 1` share one complex FFT, `z = x + i y`. With `Z = FFT(z)`, `X[k] = (Z[k] + conj(Z[N-k])) / 2` and `Y[k] = (Z[k] - conj(Z[N-k])) / 2i`.
- **Scaling is required.** Before pairing, each channel is multiplied by a power of two that brings its peak to between 0.5 and 1, and its powers are scaled back. Otherwise the rounding error of a loud channel leaks into its quiet partner. With a partner up to `1e9` times larger, each band of the quiet channel must stay within `1e-4` (`float`) or `1e-11` (`double`), relative to that band.
- A channel that is constant over the whole window has zero power in every band, whatever its partner does.
- `spread_ffts = false` (default): all channels update on the same frame. `true`: pair `p` updates `p * hop / pairs` frames later (rounded down), which lowers the worst-case work per frame. Windows of different pairs then end at different times, less than one hop apart, and `bands` holds each pair's latest spectrum; waiting until every channel has been ready does not line them up. Channels `2p` and `2p + 1` always share a window. Keep the default for features that compare channels at the same instant. With `hop < pairs`, some pairs still update on the same frame.
- The FFT work buffer is part of the object, so `process()` needs little stack.

There is no C API for it yet.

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
- `*_create` functions allocate the C++ object; destroy frees it. `*_create_in` uses caller memory (§4.1). Every create sets `*out = NULL` before validating arguments.
- `biodsp_*_process` is one sample in, one sample/struct out.
- Structs are standard-layout, `double` / `int32` / `int64` fields, suitable for `ctypes`.
- No C++ types in the header. Compiles as C99.
- ECG, EMG and EEG config structs start with `struct_size`. Fields are only ever appended. The v1.0 sizes are `BIODSP_ECG_CONFIG_V1_0_SIZE`, `BIODSP_EMG_CONFIG_V1_0_SIZE` and `BIODSP_EEG_CONFIG_V1_0_SIZE`.
- `biodsp_*_config_init(cfg, struct_size)` writes defaults and returns `biodsp_status`. It never writes beyond `struct_size`.
- `biodsp_*_create_with_config` accepts any `struct_size >=` the v1.0 size and uses defaults for fields the caller's struct lacks. The older `*_create` helpers remain and use the same defaults.
- `biodsp_eeg_create` / `create_with_config` return `BIODSP_ERR_NOMEM` if the allocation fails.
- Config exposes passband, order, notch, `rail` and `flatline_eps`. EMG also exposes RMS/onset/offset windows and threshold. EEG exposes window, hop, rail and flatline epsilon.
- Default ECG/EMG rail remains `5.0`; callers with ADC counts or microvolts must set `rail`.
- `biodsp_ecg_notch_active` / `biodsp_emg_notch_active` report whether the notch is running.
- `biodsp_ecg_get_hrv(h, out, struct_size)` returns the statistics of §3.7.1. `struct_size` must be at least `BIODSP_ECG_HRV_V1_1_SIZE`; fields are only ever appended. `irregularity_bpm` and `irregular` were added after v1.2.
- `biodsp_ecg_quality(h)` returns the value of §3.7.2.
- An EEG handle stores only the requested window size.
- The shared library exports `biodsp_*` symbols only. `SOVERSION` is 1. Static consumers define `BIODSP_STATIC` (CMake does this) so Windows headers do not `dllimport`.
- Installed and in-tree CMake targets are `biodsp::biodsp`, `biodsp::biodsp_static` and `biodsp::biodsp_headers`. The package config adds the C++ runtime (libc++ on Apple platforms or with `-stdlib=libc++`, otherwise libstdc++) so a C-only project can link the static library.

### 4.1 Handles without a heap

- `biodsp_*_create_in(out, mem, mem_size, ...)` builds the handle at `mem` and allocates nothing. ECG, EMG and EEG take a config struct; the filters and artifact detector take the same arguments as `*_create`.
- `mem` must be aligned for `double`, `int64_t` and pointers, must outlive the handle, and must not be moved or copied. `BIODSP_STORAGE(name, bytes)` declares such a buffer.
- `BIODSP_ERR_NOMEM`: `mem_size` is too small. `BIODSP_ERR_INVALID_ARG`: `mem` is `NULL` or misaligned, or the configuration is invalid. `*out` is `NULL` after any failure.
- `BIODSP_*_STORAGE_SIZE` are compile-time sizes, checked by `static_assert` in the library. They may grow in later versions. `biodsp_*_size()` returns the exact size at run time (`biodsp_eeg_size` returns 0 for an unsupported window).
- `*_destroy` accepts both kinds of handle. It frees only heap handles; caller memory can be reused afterwards.
- `BIODSP_C_NO_HEAP` removes `*_create` and `*_create_with_config`, and the library then references no allocator.
- `BIODSP_C_SINGLE_PRECISION` runs the `float` pipelines behind the same `double` interface, with the accuracy of §1.1. Inputs are range-checked before conversion.
- `BIODSP_C_ECG_MAX_FS`, `BIODSP_C_EMG_MAX_FS` and `BIODSP_C_EEG_MAX_FS` set `MaxFs` (§1.2) for the C handles. `BIODSP_*_STORAGE_SIZE` follow them. A config with a higher `fs` gets `BIODSP_ERR_INVALID_ARG`.
- These macros must be defined alike for the library source and for the application. A shared library built with default settings always computes in `double` and accepts the default rates.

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
- `--input <path>` CSV, one sample per line (optional header skipped). Comma-separated rows such as `timestamp,value` use the last non-empty field by default; a trailing comma is ignored. `--column N` selects a 0-based field. If no samples are read, the CLI prints an error and exits non-zero.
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
| EEG band powers | NumPy mean removal + Hann + `rfft` with the bin rules in §3.9 | max abs `<= 1e-8` and relative `<= 1e-8` on absolute powers |
| ECG R-peak timing | generator ground truth | median `|dt| <= 20 ms`, detection rate `>= 0.95` and no false detections on the clean+noise validation clip |
| ECG HR | `60000 / mean(RR_true)` | `|BPM - truth| <= 2` after lock |
| ECG RMSSD | RMSSD of ground-truth RR | `|RMSSD - truth| <= 5 ms` on the validation clip |

SOS coefficient arrays need not equal SciPy’s; time-domain output must.

### 6.1 ECG detection on real recordings

`tests/validate_mitbih.py` scores the detector on the MIT-BIH Arrhythmia Database: first signal of each record, one-to-one matching within ±150 ms, first 2.5 s skipped, ventricular flutter segments excluded. `--float` scores the single-precision pipeline against the same limits. Records are downloaded from PhysioNet, verified against `tests/mitdb_sha256.txt`, and not committed. `--max-fs` scores the pipeline with `MaxFs = 360`; it must meet the same limits.

| Set | Sensitivity | Positive predictivity |
| --- | --- | --- |
| All 48 records (`--all`) | `>= 99.6 %` | `>= 99.7 %` |
| CI subset (10 mostly difficult records) | `>= 99.2 %` | `>= 99.1 %` |

The same script compares HRV with the expert-labelled normal-to-normal intervals over the same 32 beats, every 8 beats, paced records excluded. The median RMSSD error of `hrv()` must be `<= 1 ms` in windows with only normal beats and `<= 5 ms` in windows with ectopic beats. The RMSSD error in atrial fibrillation and flutter is reported but not limited. `irregular` must be set in `>= 90 %` of windows with atrial fibrillation or flutter and in `<= 5 %` of those with only normal beats (`<= 10 %` in the CI subset, where noise causes false beats).

`tests/validate_quality.py` adds electrode-motion, muscle and baseline noise from the MIT-BIH Noise Stress Test Database at 12, 6, 0 and −6 dB, and reads `quality()` every 10 s. With the threshold at 0.5:

| Measure | CI subset (8 records) and `--all` |
| --- | --- |
| Area under the ROC curve | `>= 0.93` |
| Windows without added noise scored above 0.5 | `>= 96 %` |
| Bad windows scored at most 0.5 | `>= 80 %` |
| Good windows scored above 0.5 | `>= 88 %` |

### 6.2 Microcontroller targets

`tests/validate_mcu.py` builds with `arm-none-eabi-g++` and runs on QEMU's Cortex-M4F (software `double`) and Cortex-M7 (hardware `double`):

- the unit tests, all of which must pass;
- the ECG, EMG and EEG pipelines on a bit-identical input. R peaks must be at the same sample as on desktop, and every other output within `1e-9` for `double` and `1e-4` for `float` (absolute below 1, relative above). Exact equality is not required, because coefficients depend on the platform's math library and compilers may fuse multiply-adds.

The parity and code-size programs are compiled with `-fno-exceptions -fno-rtti`. CI also builds `examples/board_benchmark` for ESP32 and ESP32-S3, but does not run it. The script also reports instructions per sample. QEMU does not model how long instructions take, so no speed is claimed for any microcontroller until it is measured on hardware.

## 7. Benchmarks

`bench/bench_streaming.cpp` measures C++ per-sample latency (p50, p99, max, ns) and throughput (samples/s) for ECG, EMG, and EEG. It also reports the median over the samples that do extra work (an R peak, an FFT hop), which percentiles can hide, and the clock overhead included in every figure.

`bench/bench_python.py` runs the same pipelines with SciPy/NumPy **sample-by-sample** streaming (IIR via `sosfilt` state / per-sample loop; EEG FFT each hop). Interpreter overhead is expected; the comparison is reported, not hidden.

README quotes the numbers from the machine that produced the PR, including CPU model and OS.

## 8. Version

v1.2.1. `biodsp::version()` and `biodsp_version()` return `"1.2.1"`.
