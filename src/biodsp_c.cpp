#include "biodsp/biodsp_c.h"

#include "biodsp/biodsp.hpp"

#include <cstddef>
#include <cstring>
#include <new>

struct biodsp_bandpass {
  biodsp::ButterworthBandpass impl;
};

struct biodsp_notch {
  biodsp::NotchFilter impl;
};

struct biodsp_artifact {
  biodsp::RuntimeWindowStats<2048> stats;
  double rail = 1.0e6;
  double flatline_eps = 1.0e-9;
};

struct biodsp_ecg {
  biodsp::EcgPipeline impl;
};

struct biodsp_emg {
  biodsp::EmgPipeline impl;
};

struct biodsp_eeg {
  int window = 0;
  biodsp::EegPipeline<128>* p128 = nullptr;
  biodsp::EegPipeline<256>* p256 = nullptr;
  biodsp::EegPipeline<512>* p512 = nullptr;
  biodsp::EegPipeline<1024>* p1024 = nullptr;

  ~biodsp_eeg() {
    delete p128;
    delete p256;
    delete p512;
    delete p1024;
  }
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

biodsp_status eeg_configure(biodsp_eeg* h, const biodsp::EegConfig& cfg, int window) {
  h->window = window;
  switch (window) {
    case 128:
      h->p128 = new (std::nothrow) biodsp::EegPipeline<128>();
      if (h->p128 == nullptr) return BIODSP_ERR_NOMEM;
      return h->p128->configure(cfg) ? BIODSP_OK : BIODSP_ERR_INVALID_ARG;
    case 256:
      h->p256 = new (std::nothrow) biodsp::EegPipeline<256>();
      if (h->p256 == nullptr) return BIODSP_ERR_NOMEM;
      return h->p256->configure(cfg) ? BIODSP_OK : BIODSP_ERR_INVALID_ARG;
    case 512:
      h->p512 = new (std::nothrow) biodsp::EegPipeline<512>();
      if (h->p512 == nullptr) return BIODSP_ERR_NOMEM;
      return h->p512->configure(cfg) ? BIODSP_OK : BIODSP_ERR_INVALID_ARG;
    case 1024:
      h->p1024 = new (std::nothrow) biodsp::EegPipeline<1024>();
      if (h->p1024 == nullptr) return BIODSP_ERR_NOMEM;
      return h->p1024->configure(cfg) ? BIODSP_OK : BIODSP_ERR_INVALID_ARG;
    default:
      return BIODSP_ERR_INVALID_ARG;
  }
}

template <typename T>
bool field_fits(size_t struct_size, size_t offset) {
  return struct_size >= offset + sizeof(T);
}

void fill_eeg(const biodsp::EegSample& s, biodsp_eeg_sample* out) {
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

}  // namespace

extern "C" {

const char* biodsp_version(void) { return biodsp::version(); }

biodsp_status biodsp_bandpass_create(biodsp_bandpass** out, double fs, double low_hz, double high_hz,
                                     int order) {
  if (out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = nullptr;
  auto* h = new (std::nothrow) biodsp_bandpass();
  if (h == nullptr) {
    return BIODSP_ERR_NOMEM;
  }
  if (!h->impl.configure(fs, low_hz, high_hz, order)) {
    delete h;
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = h;
  return BIODSP_OK;
}

void biodsp_bandpass_destroy(biodsp_bandpass* h) { delete h; }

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
  return h->impl.process(x);
}

biodsp_status biodsp_bandpass_process_block(biodsp_bandpass* h, const double* in, double* out,
                                            size_t n) {
  if (h == nullptr || (n > 0 && (in == nullptr || out == nullptr))) {
    return BIODSP_ERR_INVALID_ARG;
  }
  for (size_t i = 0; i < n; ++i) {
    out[i] = h->impl.process(in[i]);
  }
  return BIODSP_OK;
}

biodsp_status biodsp_notch_create(biodsp_notch** out, double fs, double f0_hz, double q) {
  if (out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = nullptr;
  auto* h = new (std::nothrow) biodsp_notch();
  if (h == nullptr) {
    return BIODSP_ERR_NOMEM;
  }
  if (!h->impl.configure(fs, f0_hz, q)) {
    delete h;
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = h;
  return BIODSP_OK;
}

void biodsp_notch_destroy(biodsp_notch* h) { delete h; }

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
  return h->impl.process(x);
}

biodsp_status biodsp_notch_process_block(biodsp_notch* h, const double* in, double* out, size_t n) {
  if (h == nullptr || (n > 0 && (in == nullptr || out == nullptr))) {
    return BIODSP_ERR_INVALID_ARG;
  }
  for (size_t i = 0; i < n; ++i) {
    out[i] = h->impl.process(in[i]);
  }
  return BIODSP_OK;
}

biodsp_status biodsp_artifact_create(biodsp_artifact** out, size_t window, double rail,
                                     double flatline_eps) {
  if (out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = nullptr;
  if (window < 8 || window > 2048 || !biodsp::is_usable_config(rail) ||
      !biodsp::is_usable_config(flatline_eps) || !(rail > 0.0) || !(flatline_eps >= 0.0)) {
    return BIODSP_ERR_INVALID_ARG;
  }
  auto* h = new (std::nothrow) biodsp_artifact();
  if (h == nullptr) {
    return BIODSP_ERR_NOMEM;
  }
  if (!h->stats.configure(window)) {
    delete h;
    return BIODSP_ERR_INVALID_ARG;
  }
  h->rail = rail;
  h->flatline_eps = flatline_eps;
  *out = h;
  return BIODSP_OK;
}

void biodsp_artifact_destroy(biodsp_artifact* h) { delete h; }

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
    h->stats.push(0.0);
    return biodsp::kArtifactNonFinite;
  }
  if (x >= h->rail || x <= -h->rail) {
    flags |= biodsp::kArtifactSaturation;
  }
  h->stats.push(x);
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

biodsp_status biodsp_ecg_create_with_config(biodsp_ecg** out, const biodsp_ecg_config* cfg) {
  if (out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = nullptr;
  if (cfg == nullptr || cfg->struct_size < BIODSP_ECG_CONFIG_V1_0_SIZE) {
    return BIODSP_ERR_INVALID_ARG;
  }
  biodsp_ecg_config full;
  if (biodsp_ecg_config_init(&full, sizeof(full)) != BIODSP_OK) {
    return BIODSP_ERR_INVALID_ARG;
  }
  const size_t n = cfg->struct_size < sizeof(full) ? cfg->struct_size : sizeof(full);
  std::memcpy(&full, cfg, n);
  full.struct_size = sizeof(full);
  auto* h = new (std::nothrow) biodsp_ecg();
  if (h == nullptr) {
    return BIODSP_ERR_NOMEM;
  }
  if (!h->impl.configure(to_ecg(full))) {
    delete h;
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = h;
  return BIODSP_OK;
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

void biodsp_ecg_destroy(biodsp_ecg* h) { delete h; }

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
  const biodsp::EcgSample s = h->impl.process(x);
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

biodsp_status biodsp_emg_create_with_config(biodsp_emg** out, const biodsp_emg_config* cfg) {
  if (out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = nullptr;
  if (cfg == nullptr || cfg->struct_size < BIODSP_EMG_CONFIG_V1_0_SIZE) {
    return BIODSP_ERR_INVALID_ARG;
  }
  biodsp_emg_config full;
  if (biodsp_emg_config_init(&full, sizeof(full)) != BIODSP_OK) {
    return BIODSP_ERR_INVALID_ARG;
  }
  const size_t n = cfg->struct_size < sizeof(full) ? cfg->struct_size : sizeof(full);
  std::memcpy(&full, cfg, n);
  full.struct_size = sizeof(full);
  auto* h = new (std::nothrow) biodsp_emg();
  if (h == nullptr) {
    return BIODSP_ERR_NOMEM;
  }
  if (!h->impl.configure(to_emg(full))) {
    delete h;
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = h;
  return BIODSP_OK;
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

void biodsp_emg_destroy(biodsp_emg* h) { delete h; }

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
  const biodsp::EmgSample s = h->impl.process(x);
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

biodsp_status biodsp_eeg_create_with_config(biodsp_eeg** out, const biodsp_eeg_config* cfg) {
  if (out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = nullptr;
  if (cfg == nullptr || cfg->struct_size < BIODSP_EEG_CONFIG_V1_0_SIZE) {
    return BIODSP_ERR_INVALID_ARG;
  }
  biodsp_eeg_config full;
  if (biodsp_eeg_config_init(&full, sizeof(full)) != BIODSP_OK) {
    return BIODSP_ERR_INVALID_ARG;
  }
  const size_t n = cfg->struct_size < sizeof(full) ? cfg->struct_size : sizeof(full);
  std::memcpy(&full, cfg, n);
  full.struct_size = sizeof(full);
  if (full.hop < 0) {
    return BIODSP_ERR_INVALID_ARG;
  }
  auto* h = new (std::nothrow) biodsp_eeg();
  if (h == nullptr) {
    return BIODSP_ERR_NOMEM;
  }
  biodsp::EegConfig ecfg;
  ecfg.fs = full.fs;
  ecfg.hop = full.hop > 0 ? static_cast<std::size_t>(full.hop) : 0;
  ecfg.rail = full.rail;
  ecfg.flatline_eps = full.flatline_eps;
  const biodsp_status st = eeg_configure(h, ecfg, full.window);
  if (st != BIODSP_OK) {
    delete h;
    return st;
  }
  *out = h;
  return BIODSP_OK;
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

void biodsp_eeg_destroy(biodsp_eeg* h) { delete h; }

biodsp_status biodsp_eeg_reset(biodsp_eeg* h) {
  if (h == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  switch (h->window) {
    case 128:
      if (h->p128 == nullptr) return BIODSP_ERR_NOT_READY;
      h->p128->reset();
      break;
    case 256:
      if (h->p256 == nullptr) return BIODSP_ERR_NOT_READY;
      h->p256->reset();
      break;
    case 512:
      if (h->p512 == nullptr) return BIODSP_ERR_NOT_READY;
      h->p512->reset();
      break;
    case 1024:
      if (h->p1024 == nullptr) return BIODSP_ERR_NOT_READY;
      h->p1024->reset();
      break;
    default:
      return BIODSP_ERR_NOT_READY;
  }
  return BIODSP_OK;
}

biodsp_status biodsp_eeg_process(biodsp_eeg* h, double x, biodsp_eeg_sample* out) {
  if (h == nullptr || out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  biodsp::EegSample s{};
  switch (h->window) {
    case 128:
      if (h->p128 == nullptr) return BIODSP_ERR_NOT_READY;
      s = h->p128->process(x);
      break;
    case 256:
      if (h->p256 == nullptr) return BIODSP_ERR_NOT_READY;
      s = h->p256->process(x);
      break;
    case 512:
      if (h->p512 == nullptr) return BIODSP_ERR_NOT_READY;
      s = h->p512->process(x);
      break;
    case 1024:
      if (h->p1024 == nullptr) return BIODSP_ERR_NOT_READY;
      s = h->p1024->process(x);
      break;
    default:
      return BIODSP_ERR_NOT_READY;
  }
  fill_eeg(s, out);
  return BIODSP_OK;
}

}  // extern "C"
