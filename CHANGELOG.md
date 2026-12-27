# Changelog

## 1.3.0

- **Irregular rhythm warning:** `hrv().irregular` (C: `biodsp_ecg_hrv.irregular`) says that the rhythm is too uneven to trust the HRV values, as in atrial fibrillation. `hrv().irregularity_bpm` is the number behind it. A hint, not a diagnosis. Existing results do not change.
- C: `biodsp_ecg_hrv` has new fields at its end. Programs built against older headers keep working.
- Clearer documentation of `MultiEegConfig::spread_ffts`: when to leave it off, and why channels of different pairs are not from the same instant.

## 1.2.1

Packaging only: signal processing and results are the same as in 1.2.0.

- **Arduino and PlatformIO packages.** Sketches use `#include <BioDSP.h>`, or `<BioDSP_C.h>` for the C API.
- New starter sketch, `examples/heart_rate`.

## 1.2.0

Existing pipelines give the same results as in 1.1.0. Figures are from an emulated Cortex-M4F in `float`.

### Added

- **Multi-channel EEG:** `MultiEegPipeline<Channels, Window>` and `MultiEegPipelineF` process several channels sampled together. 8 channels take 13.7 KB, where 8 separate pipelines took 99.8 KB in 1.1.0. `spread_ffts` optionally spreads the FFTs over time. C++ only for now.
- **Smaller pipelines:** a `MaxFs` template parameter sets the highest sample rate a pipeline accepts and sizes its memory to match. ECG at 250 Hz falls from 13.9 to 3.3 KB. From C, use `BIODSP_C_ECG_MAX_FS`, `BIODSP_C_EMG_MAX_FS` and `BIODSP_C_EEG_MAX_FS`.

### Changed

- The worst 256-sample EEG hop falls from 84,000 to 37,000 instructions.
- EEG and ECG pipelines are smaller even with the defaults.

### Upgrading

- `EegPipeline::configure()` now refuses sample rates above 4096 Hz exactly. It used to accept up to just under 4097 Hz.
- The pipeline templates have one more parameter, with a default. Only code that passes them as template template arguments or forward-declares them needs a change.

### Known limits

- Nothing has been run or timed on real microcontroller hardware yet.

## 1.1.0

Everything that worked with 1.0.0 still works and gives the same results, apart from the two notes under "Upgrading".

### Added

- **`float` pipelines and filters** (`EcgPipelineF`, `EmgPipelineF`, `EegPipelineF<Window>`) for chips without a double-precision FPU. On an emulated Cortex-M4F they roughly halve RAM and cut the worst 256-sample EEG hop from 772,000 to 84,000 instructions. ECG detection on MIT-BIH is the same as with `double`.
- **C handles without a heap:** `biodsp_*_create_in()` builds a handle in memory you provide. `BIODSP_C_NO_HEAP` removes the allocating functions, and `BIODSP_C_SINGLE_PRECISION` makes the C API compute in `float`.
- **HRV without ectopic beats:** `EcgPipeline::hrv()` and `biodsp_ecg_get_hrv()`. In MIT-BIH windows with ectopic beats, the median RMSSD error falls from 100 ms to 2.5 ms. Not suitable for atrial fibrillation.
- **ECG signal quality:** `EcgPipeline::quality()` and `biodsp_ecg_quality()` rate from 0 to 1 how far recent beats can be trusted.
- The board benchmark sketch times both `double` and `float`.

### Upgrading

- Class names such as `EcgPipeline` are now aliases of templates. Code that includes the headers is unaffected; a forward declaration like `class EcgPipeline;` no longer compiles.
- `EcgPipeline` needs about 0.9 KB more memory.

### Known limits

- Nothing has been run or timed on real microcontroller hardware yet.
- `float` is less accurate for filters with a very low cutoff at a high sample rate (`SPEC.md` §1.1).

## 1.0.0

First release: streaming ECG, EMG and EEG pipelines, Butterworth and notch filters, artifact flags, a C99 API and a command-line tool.
