#include "biodsp/biodsp_c.h"

#include "biodsp/biodsp.hpp"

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
  int window = 256;
  biodsp::EegPipeline<128> p128;
  biodsp::EegPipeline<256> p256;
  biodsp::EegPipeline<512> p512;
  biodsp::EegPipeline<1024> p1024;
};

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
  if (out == nullptr || window < 8 || window > 2048) {
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = nullptr;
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

biodsp_status biodsp_ecg_create(biodsp_ecg** out, double fs, int enable_notch, double notch_hz) {
  if (out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = nullptr;
  auto* h = new (std::nothrow) biodsp_ecg();
  if (h == nullptr) {
    return BIODSP_ERR_NOMEM;
  }
  biodsp::EcgConfig cfg;
  cfg.fs = fs;
  cfg.enable_notch = enable_notch != 0;
  cfg.notch_hz = notch_hz;
  if (!h->impl.configure(cfg)) {
    delete h;
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = h;
  return BIODSP_OK;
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

biodsp_status biodsp_emg_create(biodsp_emg** out, double fs, double threshold, int enable_notch,
                                double notch_hz) {
  if (out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = nullptr;
  auto* h = new (std::nothrow) biodsp_emg();
  if (h == nullptr) {
    return BIODSP_ERR_NOMEM;
  }
  biodsp::EmgConfig cfg;
  cfg.fs = fs;
  cfg.threshold = threshold;
  cfg.enable_notch = enable_notch != 0;
  cfg.notch_hz = notch_hz;
  if (!h->impl.configure(cfg)) {
    delete h;
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = h;
  return BIODSP_OK;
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

static bool eeg_configure(biodsp_eeg* h, double fs, int window, int hop) {
  biodsp::EegConfig cfg;
  cfg.fs = fs;
  cfg.hop = hop > 0 ? static_cast<std::size_t>(hop) : 0;
  h->window = window;
  switch (window) {
    case 128:
      return h->p128.configure(cfg);
    case 256:
      return h->p256.configure(cfg);
    case 512:
      return h->p512.configure(cfg);
    case 1024:
      return h->p1024.configure(cfg);
    default:
      return false;
  }
}

biodsp_status biodsp_eeg_create(biodsp_eeg** out, double fs, int window, int hop) {
  if (out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = nullptr;
  auto* h = new (std::nothrow) biodsp_eeg();
  if (h == nullptr) {
    return BIODSP_ERR_NOMEM;
  }
  if (!eeg_configure(h, fs, window, hop)) {
    delete h;
    return BIODSP_ERR_INVALID_ARG;
  }
  *out = h;
  return BIODSP_OK;
}

void biodsp_eeg_destroy(biodsp_eeg* h) { delete h; }

biodsp_status biodsp_eeg_reset(biodsp_eeg* h) {
  if (h == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  switch (h->window) {
    case 128:
      h->p128.reset();
      break;
    case 256:
      h->p256.reset();
      break;
    case 512:
      h->p512.reset();
      break;
    case 1024:
      h->p1024.reset();
      break;
    default:
      return BIODSP_ERR_NOT_READY;
  }
  return BIODSP_OK;
}

static void fill_eeg(const biodsp::EegSample& s, biodsp_eeg_sample* out) {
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

biodsp_status biodsp_eeg_process(biodsp_eeg* h, double x, biodsp_eeg_sample* out) {
  if (h == nullptr || out == nullptr) {
    return BIODSP_ERR_INVALID_ARG;
  }
  biodsp::EegSample s{};
  switch (h->window) {
    case 128:
      s = h->p128.process(x);
      break;
    case 256:
      s = h->p256.process(x);
      break;
    case 512:
      s = h->p512.process(x);
      break;
    case 1024:
      s = h->p1024.process(x);
      break;
    default:
      return BIODSP_ERR_NOT_READY;
  }
  fill_eeg(s, out);
  return BIODSP_OK;
}

}  // extern "C"
