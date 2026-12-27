#include "../include/biodsp/biodsp_c.h"

#include "../include/biodsp/biodsp.hpp"

#include <cstddef>
#include <cstdint>
#include <cstring>
#include <new>

#if defined(BIODSP_C_SINGLE_PRECISION)
using biodsp_c_sample = float;
#else
using biodsp_c_sample = double;
#endif

// on_heap tells *_destroy whether the library or the caller owns the memory.
struct biodsp_bandpass {
  biodsp::BasicButterworthBandpass<biodsp_c_sample> impl;
  bool on_heap = false;
};

struct biodsp_notch {
  biodsp::BasicNotchFilter<biodsp_c_sample> impl;
  bool on_heap = false;
};

struct biodsp_artifact {
  biodsp::RuntimeWindowStats<2048, biodsp_c_sample> stats;
  double rail = 1.0e6;
  double flatline_eps = 1.0e-9;
  bool on_heap = false;
};

struct biodsp_ecg {
  biodsp::BasicEcgPipeline<biodsp_c_sample, BIODSP_C_ECG_MAX_FS> impl;
  bool on_heap = false;
};

struct biodsp_emg {
  biodsp::BasicEmgPipeline<biodsp_c_sample, BIODSP_C_EMG_MAX_FS> impl;
  bool on_heap = false;
};

// The pipeline for one window size follows in EegHandle<window>.
struct biodsp_eeg {
  int window = 0;
  bool on_heap = false;
};

namespace {

biodsp::EcgConfig to_ecg(const biodsp_ecg_config& c) {
  biodsp::EcgConfig cfg;
  cfg.fs = c.fs;
  cfg.low_hz = c.low_hz;
  cfg.high_hz = c.high_hz;
  cfg.order = c.order;
  cfg.enable_notch = c.enable_notch != 0;
  cfg.notch_hz = c.notch_hz;
  cfg.notch_q = c.notch_q;
  cfg.rail = c.rail;
  cfg.flatline_eps = c.flatline_eps;
  return cfg;
}

biodsp::EmgConfig to_emg(const biodsp_emg_config& c) {
  biodsp::EmgConfig cfg;
  cfg.fs = c.fs;
  cfg.low_hz = c.low_hz;
  cfg.high_hz = c.high_hz;
  cfg.order = c.order;
  cfg.enable_notch = c.enable_notch != 0;
  cfg.notch_hz = c.notch_hz;
  cfg.notch_q = c.notch_q;
  cfg.rms_window_s = c.rms_window_s;
  cfg.threshold = c.threshold;
  cfg.onset_s = c.onset_s;
  cfg.offset_s = c.offset_s;
  cfg.rail = c.rail;
  cfg.flatline_eps = c.flatline_eps;
  return cfg;
}

template <std::size_t Window>
struct EegHandle : biodsp_eeg {
  biodsp::EegPipeline<Window, biodsp_c_sample, BIODSP_C_EEG_MAX_FS> impl;
};

// Calls f(handle) with the type that matches h->window.
template <typename F>
biodsp_status with_eeg(biodsp_eeg* h, F f) {
  switch (h->window) {
    case 128: return f(static_cast<EegHandle<128>*>(h));
    case 256: return f(static_cast<EegHandle<256>*>(h));
    case 512: return f(static_cast<EegHandle<512>*>(h));
    case 1024: return f(static_cast<EegHandle<1024>*>(h));
    default: return BIODSP_ERR_NOT_READY;
  }
}

// Where a handle lives: caller memory, or the heap for the plain *_create calls.
struct Memory {
  void* data = nullptr;
  std::size_t size = 0;
  bool heap = false;
};

#if !defined(BIODSP_C_NO_HEAP)
constexpr Memory kHeap{nullptr, 0, true};
#endif

template <typename Handle>
void destroy(Handle* h) {
  if (h == nullptr) {
    return;
  }
#if !defined(BIODSP_C_NO_HEAP)
  if (h->on_heap) {
    delete h;
    return;
  }
#endif
  h->~Handle();
}

template <typename Handle>
biodsp_status construct(Handle*& h, const Memory& mem) {
  h = nullptr;
  if (mem.heap) {
#if !defined(BIODSP_C_NO_HEAP)
    h = new (std::nothrow) Handle();
#endif
    if (h == nullptr) {
      return BIODSP_ERR_NOMEM;
    }
  } else {
    if (mem.data == nullptr || reinterpret_cast<std::uintptr_t>(mem.data) % alignof(Handle) != 0) {
      return BIODSP_ERR_INVALID_ARG;
    }
    if (mem.size < sizeof(Handle)) {
      return BIODSP_ERR_NOMEM;
    }
    h = new (mem.data) Handle();
  }
  h->on_heap = mem.heap;
  return BIODSP_OK;
}

// Constructs a handle, runs configure(handle), and publishes it only on success.
template <typename Handle, typename Public, typename F>
biodsp_status create(Public** out, const Memory& mem, F configure) {
  Handle* h = nullptr;
  const biodsp_status st = construct(h, mem);
  if (st != BIODSP_OK) {
    return st;
  }
  if (!configure(*h)) {
    destroy(h);
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = h;
  return BIODSP_OK;
}

// Converts an input sample. Values the double check rejects must stay rejected:
// rounding could bring them back into range, or the cast could overflow.
biodsp_c_sample to_sample(double x) {
#if defined(BIODSP_C_SINGLE_PRECISION)
  return biodsp::is_usable(x) ? static_cast<float>(x) : 1.0e30f;
#else
  return x;
#endif
}

// The header's storage sizes must hold the real objects on every platform.
static_assert(sizeof(biodsp_bandpass) <= BIODSP_BANDPASS_STORAGE_SIZE);
static_assert(sizeof(biodsp_notch) <= BIODSP_NOTCH_STORAGE_SIZE);
static_assert(sizeof(biodsp_artifact) <= BIODSP_ARTIFACT_STORAGE_SIZE);
static_assert(sizeof(biodsp_ecg) <= BIODSP_ECG_STORAGE_SIZE);
static_assert(sizeof(biodsp_emg) <= BIODSP_EMG_STORAGE_SIZE);
static_assert(sizeof(EegHandle<128>) <= BIODSP_EEG_STORAGE_SIZE(128));
static_assert(sizeof(EegHandle<256>) <= BIODSP_EEG_STORAGE_SIZE(256));
static_assert(sizeof(EegHandle<512>) <= BIODSP_EEG_STORAGE_SIZE(512));
static_assert(sizeof(EegHandle<1024>) <= BIODSP_EEG_STORAGE_SIZE(1024));

template <typename T>
bool field_fits(size_t struct_size, size_t offset) {
  return struct_size >= offset + sizeof(T);
}

void fill_eeg(const biodsp::BasicEegSample<biodsp_c_sample>& s, biodsp_eeg_sample* out) {
  out->delta_abs = s.bands.delta_abs;
  out->theta_abs = s.bands.theta_abs;
  out->alpha_abs = s.bands.alpha_abs;
  out->beta_abs = s.bands.beta_abs;
  out->gamma_abs = s.bands.gamma_abs;
  out->delta_rel = s.bands.delta_rel;
  out->theta_rel = s.bands.theta_rel;
  out->alpha_rel = s.bands.alpha_rel;
  out->beta_rel = s.bands.beta_rel;
  out->gamma_rel = s.bands.gamma_rel;
  out->spectrum_ready = s.spectrum_ready ? 1 : 0;
  out->artifacts = s.artifacts;
  out->sample_index = s.sample_index;
}

biodsp_status bandpass_create(const Memory& mem, biodsp_bandpass** out, double fs, double low_hz, double high_hz, int order) {
  if (out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = nullptr;
  return create<biodsp_bandpass>(out, mem, [&](biodsp_bandpass& h) {
    return h.impl.configure(fs, low_hz, high_hz, order);
  });
}

biodsp_status notch_create(const Memory& mem, biodsp_notch** out, double fs, double f0_hz, double q) {
  if (out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = nullptr;
  return create<biodsp_notch>(out, mem, [&](biodsp_notch& h) {
    return h.impl.configure(fs, f0_hz, q);
  });
}

biodsp_status artifact_create(const Memory& mem, biodsp_artifact** out, size_t window, double rail, double flatline_eps) {
  if (out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = nullptr;
  if (window < 8 || window > 2048 || !biodsp::is_usable_config(rail) ||
      !biodsp::is_usable_config(flatline_eps) || !(rail > 0.0) || !(flatline_eps >= 0.0)) {
    return BIODSP_ERR_INVALID_ARG;
  }
  return create<biodsp_artifact>(out, mem, [&](biodsp_artifact& h) {
    h.rail = rail;
    h.flatline_eps = flatline_eps;
    return h.stats.configure(window);
  });
}

// Copies the caller's config over the defaults, so a shorter v1.0 struct still works.
template <typename Config>
bool load_config(Config& full, const Config* cfg, size_t min_size,
                 biodsp_status (*init)(Config*, size_t)) {
  if (cfg == nullptr || cfg->struct_size < min_size || init(&full, sizeof(full)) != BIODSP_OK) {
    return false;
  }
  std::memcpy(&full, cfg, cfg->struct_size < sizeof(full) ? cfg->struct_size : sizeof(full));
  full.struct_size = sizeof(full);
  return true;
}

biodsp_status ecg_create(const Memory& mem, biodsp_ecg** out, const biodsp_ecg_config* cfg) {
  if (out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = nullptr;
  biodsp_ecg_config full;
  if (!load_config(full, cfg, BIODSP_ECG_CONFIG_V1_0_SIZE, biodsp_ecg_config_init)) {
    return BIODSP_ERR_INVALID_ARG;
  }
  return create<biodsp_ecg>(out, mem, [&](biodsp_ecg& h) {
    return h.impl.configure(to_ecg(full));
  });
}

biodsp_status emg_create(const Memory& mem, biodsp_emg** out, const biodsp_emg_config* cfg) {
  if (out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = nullptr;
  biodsp_emg_config full;
  if (!load_config(full, cfg, BIODSP_EMG_CONFIG_V1_0_SIZE, biodsp_emg_config_init)) {
    return BIODSP_ERR_INVALID_ARG;
  }
  return create<biodsp_emg>(out, mem, [&](biodsp_emg& h) {
    return h.impl.configure(to_emg(full));
  });
}

template <std::size_t Window>
biodsp_status eeg_create_window(const Memory& mem, biodsp_eeg** out, const biodsp::EegConfig& cfg) {
  return create<EegHandle<Window>>(out, mem, [&](EegHandle<Window>& h) {
    h.window = static_cast<int>(Window);
    return h.impl.configure(cfg);
  });
}

biodsp_status eeg_create(const Memory& mem, biodsp_eeg** out, const biodsp_eeg_config* cfg) {
  if (out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = nullptr;
  biodsp_eeg_config full;
  if (!load_config(full, cfg, BIODSP_EEG_CONFIG_V1_0_SIZE, biodsp_eeg_config_init) || full.hop < 0) {
    return BIODSP_ERR_INVALID_ARG;
  }
  biodsp::EegConfig ecfg;
  ecfg.fs = full.fs;
  ecfg.hop = static_cast<std::size_t>(full.hop);
  ecfg.rail = full.rail;
  ecfg.flatline_eps = full.flatline_eps;
  switch (full.window) {
    case 128: return eeg_create_window<128>(mem, out, ecfg);
    case 256: return eeg_create_window<256>(mem, out, ecfg);
    case 512: return eeg_create_window<512>(mem, out, ecfg);
    case 1024: return eeg_create_window<1024>(mem, out, ecfg);
    default: return BIODSP_ERR_INVALID_ARG;
  }
}

}  // namespace

extern "C" {

const char* biodsp_version(void) { return biodsp::version(); }

size_t biodsp_bandpass_size(void) { return sizeof(biodsp_bandpass); }

biodsp_status biodsp_bandpass_create_in(biodsp_bandpass** out, void* mem, size_t mem_size, double fs, double low_hz, double high_hz, int order) {
  return bandpass_create({mem, mem_size, false}, out, fs, low_hz, high_hz, order);
}

#if !defined(BIODSP_C_NO_HEAP)
biodsp_status biodsp_bandpass_create(biodsp_bandpass** out, double fs, double low_hz, double high_hz, int order) {
  return bandpass_create(kHeap, out, fs, low_hz, high_hz, order);
}
#endif

void biodsp_bandpass_destroy(biodsp_bandpass* h) { destroy(h); }

biodsp_status biodsp_bandpass_reset(biodsp_bandpass* h) {
  if (h == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  h->impl.reset();
  return BIODSP_OK;
}

double biodsp_bandpass_process(biodsp_bandpass* h, double x) {
  if (h == nullptr) {
    return 0.0;
  }
  return static_cast<double>(h->impl.process(to_sample(x)));
}

biodsp_status biodsp_bandpass_process_block(biodsp_bandpass* h, const double* in, double* out,
                                            size_t n) {
  if (h == nullptr || (n > 0 && (in == nullptr || out == nullptr))) {
    return BIODSP_ERR_INVALID_ARG;
  }
  for (size_t i = 0; i < n; ++i) {
    out[i] = static_cast<double>(h->impl.process(to_sample(in[i])));
  }
  return BIODSP_OK;
}

size_t biodsp_notch_size(void) { return sizeof(biodsp_notch); }

biodsp_status biodsp_notch_create_in(biodsp_notch** out, void* mem, size_t mem_size, double fs, double f0_hz, double q) {
  return notch_create({mem, mem_size, false}, out, fs, f0_hz, q);
}

#if !defined(BIODSP_C_NO_HEAP)
biodsp_status biodsp_notch_create(biodsp_notch** out, double fs, double f0_hz, double q) {
  return notch_create(kHeap, out, fs, f0_hz, q);
}
#endif

void biodsp_notch_destroy(biodsp_notch* h) { destroy(h); }

biodsp_status biodsp_notch_reset(biodsp_notch* h) {
  if (h == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  h->impl.reset();
  return BIODSP_OK;
}

double biodsp_notch_process(biodsp_notch* h, double x) {
  if (h == nullptr) {
    return 0.0;
  }
  return static_cast<double>(h->impl.process(to_sample(x)));
}

biodsp_status biodsp_notch_process_block(biodsp_notch* h, const double* in, double* out, size_t n) {
  if (h == nullptr || (n > 0 && (in == nullptr || out == nullptr))) {
    return BIODSP_ERR_INVALID_ARG;
  }
  for (size_t i = 0; i < n; ++i) {
    out[i] = static_cast<double>(h->impl.process(to_sample(in[i])));
  }
  return BIODSP_OK;
}

size_t biodsp_artifact_size(void) { return sizeof(biodsp_artifact); }

biodsp_status biodsp_artifact_create_in(biodsp_artifact** out, void* mem, size_t mem_size, size_t window, double rail, double flatline_eps) {
  return artifact_create({mem, mem_size, false}, out, window, rail, flatline_eps);
}

#if !defined(BIODSP_C_NO_HEAP)
biodsp_status biodsp_artifact_create(biodsp_artifact** out, size_t window, double rail, double flatline_eps) {
  return artifact_create(kHeap, out, window, rail, flatline_eps);
}
#endif

void biodsp_artifact_destroy(biodsp_artifact* h) { destroy(h); }

biodsp_status biodsp_artifact_reset(biodsp_artifact* h) {
  if (h == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  h->stats.reset();
  return BIODSP_OK;
}

uint32_t biodsp_artifact_process(biodsp_artifact* h, double x) {
  if (h == nullptr) {
    return 0;
  }
  uint32_t flags = 0;
  if (!biodsp::is_usable(x)) {
    h->stats.push(biodsp_c_sample(0));
    return biodsp::kArtifactNonFinite;
  }
  if (x >= h->rail || x <= -h->rail) {
    flags |= biodsp::kArtifactSaturation;
  }
  h->stats.push(to_sample(x));
  if (h->stats.full() && h->stats.stddev() <= h->flatline_eps) {
    flags |= biodsp::kArtifactFlatline;
  }
  return flags;
}

biodsp_status biodsp_ecg_config_init(biodsp_ecg_config* cfg, size_t struct_size) {
  if (cfg == nullptr || struct_size < sizeof(size_t)) {
    return BIODSP_ERR_INVALID_ARG;
  }
  const size_t n = struct_size < sizeof(*cfg) ? struct_size : sizeof(*cfg);
  std::memset(cfg, 0, n);
  const biodsp::EcgConfig d{};
  cfg->struct_size = struct_size;
  if (field_fits<double>(n, offsetof(biodsp_ecg_config, fs))) cfg->fs = d.fs;
  if (field_fits<double>(n, offsetof(biodsp_ecg_config, low_hz))) cfg->low_hz = d.low_hz;
  if (field_fits<double>(n, offsetof(biodsp_ecg_config, high_hz))) cfg->high_hz = d.high_hz;
  if (field_fits<int>(n, offsetof(biodsp_ecg_config, order))) cfg->order = d.order;
  if (field_fits<int>(n, offsetof(biodsp_ecg_config, enable_notch))) {
    cfg->enable_notch = d.enable_notch ? 1 : 0;
  }
  if (field_fits<double>(n, offsetof(biodsp_ecg_config, notch_hz))) cfg->notch_hz = d.notch_hz;
  if (field_fits<double>(n, offsetof(biodsp_ecg_config, notch_q))) cfg->notch_q = d.notch_q;
  if (field_fits<double>(n, offsetof(biodsp_ecg_config, rail))) cfg->rail = d.rail;
  if (field_fits<double>(n, offsetof(biodsp_ecg_config, flatline_eps))) {
    cfg->flatline_eps = d.flatline_eps;
  }
  return BIODSP_OK;
}

size_t biodsp_ecg_size(void) { return sizeof(biodsp_ecg); }

biodsp_status biodsp_ecg_create_in(biodsp_ecg** out, void* mem, size_t mem_size,
                                   const biodsp_ecg_config* cfg) {
  return ecg_create({mem, mem_size, false}, out, cfg);
}

#if !defined(BIODSP_C_NO_HEAP)
biodsp_status biodsp_ecg_create_with_config(biodsp_ecg** out, const biodsp_ecg_config* cfg) {
  return ecg_create(kHeap, out, cfg);
}

biodsp_status biodsp_ecg_create(biodsp_ecg** out, double fs, int enable_notch, double notch_hz) {
  biodsp_ecg_config cfg;
  if (biodsp_ecg_config_init(&cfg, sizeof(cfg)) != BIODSP_OK) {
    return BIODSP_ERR_INVALID_ARG;
  }
  cfg.fs = fs;
  cfg.enable_notch = enable_notch;
  cfg.notch_hz = notch_hz;
  return biodsp_ecg_create_with_config(out, &cfg);
}
#endif

void biodsp_ecg_destroy(biodsp_ecg* h) { destroy(h); }

biodsp_status biodsp_ecg_reset(biodsp_ecg* h) {
  if (h == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  h->impl.reset();
  return BIODSP_OK;
}

biodsp_status biodsp_ecg_process(biodsp_ecg* h, double x, biodsp_ecg_sample* out) {
  if (h == nullptr || out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  const auto s = h->impl.process(to_sample(x));
  out->filtered = s.filtered;
  out->integrated = s.integrated;
  out->r_peak = s.r_peak ? 1 : 0;
  out->r_index = s.r_index;
  out->bpm = s.bpm;
  out->rmssd_ms = s.rmssd_ms;
  out->sdnn_ms = s.sdnn_ms;
  out->artifacts = s.artifacts;
  out->sample_index = s.sample_index;
  return BIODSP_OK;
}

int biodsp_ecg_notch_active(const biodsp_ecg* h) {
  return (h != nullptr && h->impl.notch_active()) ? 1 : 0;
}

double biodsp_ecg_quality(const biodsp_ecg* h) { return h != nullptr ? h->impl.quality() : 0.0; }

biodsp_status biodsp_ecg_get_hrv(const biodsp_ecg* h, biodsp_ecg_hrv* out, size_t struct_size) {
  if (h == nullptr || out == nullptr || struct_size < BIODSP_ECG_HRV_V1_1_SIZE) {
    return BIODSP_ERR_INVALID_ARG;
  }
  const biodsp::EcgHrv v = h->impl.hrv();
  biodsp_ecg_hrv full{};
  full.rr_count = v.rr_count;
  full.nn_count = v.nn_count;
  full.nn_pairs = v.nn_pairs;
  full.mean_nn_ms = v.mean_nn_ms;
  full.rmssd_ms = v.rmssd_ms;
  full.sdnn_ms = v.sdnn_ms;
  full.irregularity_bpm = v.irregularity_bpm;
  full.irregular = v.irregular ? 1 : 0;
  std::memset(out, 0, struct_size);
  std::memcpy(out, &full, struct_size < sizeof(full) ? struct_size : sizeof(full));
  return BIODSP_OK;
}

biodsp_status biodsp_emg_config_init(biodsp_emg_config* cfg, size_t struct_size) {
  if (cfg == nullptr || struct_size < sizeof(size_t)) {
    return BIODSP_ERR_INVALID_ARG;
  }
  const size_t n = struct_size < sizeof(*cfg) ? struct_size : sizeof(*cfg);
  std::memset(cfg, 0, n);
  const biodsp::EmgConfig d{};
  cfg->struct_size = struct_size;
  if (field_fits<double>(n, offsetof(biodsp_emg_config, fs))) cfg->fs = d.fs;
  if (field_fits<double>(n, offsetof(biodsp_emg_config, low_hz))) cfg->low_hz = d.low_hz;
  if (field_fits<double>(n, offsetof(biodsp_emg_config, high_hz))) cfg->high_hz = d.high_hz;
  if (field_fits<int>(n, offsetof(biodsp_emg_config, order))) cfg->order = d.order;
  if (field_fits<int>(n, offsetof(biodsp_emg_config, enable_notch))) {
    cfg->enable_notch = d.enable_notch ? 1 : 0;
  }
  if (field_fits<double>(n, offsetof(biodsp_emg_config, notch_hz))) cfg->notch_hz = d.notch_hz;
  if (field_fits<double>(n, offsetof(biodsp_emg_config, notch_q))) cfg->notch_q = d.notch_q;
  if (field_fits<double>(n, offsetof(biodsp_emg_config, rms_window_s))) cfg->rms_window_s = d.rms_window_s;
  if (field_fits<double>(n, offsetof(biodsp_emg_config, threshold))) cfg->threshold = d.threshold;
  if (field_fits<double>(n, offsetof(biodsp_emg_config, onset_s))) cfg->onset_s = d.onset_s;
  if (field_fits<double>(n, offsetof(biodsp_emg_config, offset_s))) cfg->offset_s = d.offset_s;
  if (field_fits<double>(n, offsetof(biodsp_emg_config, rail))) cfg->rail = d.rail;
  if (field_fits<double>(n, offsetof(biodsp_emg_config, flatline_eps))) {
    cfg->flatline_eps = d.flatline_eps;
  }
  return BIODSP_OK;
}

size_t biodsp_emg_size(void) { return sizeof(biodsp_emg); }

biodsp_status biodsp_emg_create_in(biodsp_emg** out, void* mem, size_t mem_size,
                                   const biodsp_emg_config* cfg) {
  return emg_create({mem, mem_size, false}, out, cfg);
}

#if !defined(BIODSP_C_NO_HEAP)
biodsp_status biodsp_emg_create_with_config(biodsp_emg** out, const biodsp_emg_config* cfg) {
  return emg_create(kHeap, out, cfg);
}

biodsp_status biodsp_emg_create(biodsp_emg** out, double fs, double threshold, int enable_notch,
                                double notch_hz) {
  biodsp_emg_config cfg;
  if (biodsp_emg_config_init(&cfg, sizeof(cfg)) != BIODSP_OK) {
    return BIODSP_ERR_INVALID_ARG;
  }
  cfg.fs = fs;
  cfg.threshold = threshold;
  cfg.enable_notch = enable_notch;
  cfg.notch_hz = notch_hz;
  return biodsp_emg_create_with_config(out, &cfg);
}
#endif

void biodsp_emg_destroy(biodsp_emg* h) { destroy(h); }

biodsp_status biodsp_emg_reset(biodsp_emg* h) {
  if (h == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  h->impl.reset();
  return BIODSP_OK;
}

biodsp_status biodsp_emg_process(biodsp_emg* h, double x, biodsp_emg_sample* out) {
  if (h == nullptr || out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  const auto s = h->impl.process(to_sample(x));
  out->filtered = s.filtered;
  out->rectified = s.rectified;
  out->envelope = s.envelope;
  out->active = s.active ? 1 : 0;
  out->onset = s.onset ? 1 : 0;
  out->offset = s.offset ? 1 : 0;
  out->artifacts = s.artifacts;
  out->sample_index = s.sample_index;
  return BIODSP_OK;
}

int biodsp_emg_notch_active(const biodsp_emg* h) {
  return (h != nullptr && h->impl.notch_active()) ? 1 : 0;
}

biodsp_status biodsp_eeg_config_init(biodsp_eeg_config* cfg, size_t struct_size) {
  if (cfg == nullptr || struct_size < sizeof(size_t)) {
    return BIODSP_ERR_INVALID_ARG;
  }
  const size_t n = struct_size < sizeof(*cfg) ? struct_size : sizeof(*cfg);
  std::memset(cfg, 0, n);
  const biodsp::EegConfig d{};
  cfg->struct_size = struct_size;
  if (field_fits<double>(n, offsetof(biodsp_eeg_config, fs))) cfg->fs = d.fs;
  if (field_fits<int>(n, offsetof(biodsp_eeg_config, window))) cfg->window = 256;
  if (field_fits<int>(n, offsetof(biodsp_eeg_config, hop))) cfg->hop = 0;
  if (field_fits<double>(n, offsetof(biodsp_eeg_config, rail))) cfg->rail = d.rail;
  if (field_fits<double>(n, offsetof(biodsp_eeg_config, flatline_eps))) {
    cfg->flatline_eps = d.flatline_eps;
  }
  return BIODSP_OK;
}

size_t biodsp_eeg_size(int window) {
  switch (window) {
    case 128: return sizeof(EegHandle<128>);
    case 256: return sizeof(EegHandle<256>);
    case 512: return sizeof(EegHandle<512>);
    case 1024: return sizeof(EegHandle<1024>);
    default: return 0;
  }
}

biodsp_status biodsp_eeg_create_in(biodsp_eeg** out, void* mem, size_t mem_size,
                                   const biodsp_eeg_config* cfg) {
  return eeg_create({mem, mem_size, false}, out, cfg);
}

#if !defined(BIODSP_C_NO_HEAP)
biodsp_status biodsp_eeg_create_with_config(biodsp_eeg** out, const biodsp_eeg_config* cfg) {
  return eeg_create(kHeap, out, cfg);
}

biodsp_status biodsp_eeg_create(biodsp_eeg** out, double fs, int window, int hop) {
  biodsp_eeg_config cfg;
  if (biodsp_eeg_config_init(&cfg, sizeof(cfg)) != BIODSP_OK) {
    return BIODSP_ERR_INVALID_ARG;
  }
  cfg.fs = fs;
  cfg.window = window;
  cfg.hop = hop;
  return biodsp_eeg_create_with_config(out, &cfg);
}
#endif

void biodsp_eeg_destroy(biodsp_eeg* h) {
  if (h != nullptr) {
    (void)with_eeg(h, [](auto* e) {
      destroy(e);
      return BIODSP_OK;
    });
  }
}

biodsp_status biodsp_eeg_reset(biodsp_eeg* h) {
  if (h == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  return with_eeg(h, [](auto* e) {
    e->impl.reset();
    return BIODSP_OK;
  });
}

biodsp_status biodsp_eeg_process(biodsp_eeg* h, double x, biodsp_eeg_sample* out) {
  if (h == nullptr || out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  return with_eeg(h, [&](auto* e) {
    fill_eeg(e->impl.process(to_sample(x)), out);
    return BIODSP_OK;
  });
}

}  // extern "C"
