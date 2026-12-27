#ifndef BIODSP_C_H
#define BIODSP_C_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#if defined(_WIN32) && defined(BIODSP_SHARED) && !defined(BIODSP_STATIC)
#if defined(BIODSP_BUILDING_DLL)
#define BIODSP_API __declspec(dllexport)
#else
#define BIODSP_API __declspec(dllimport)
#endif
#elif defined(__GNUC__) || defined(__clang__)
#define BIODSP_API __attribute__((visibility("default")))
#else
#define BIODSP_API
#endif

typedef enum biodsp_status {
  BIODSP_OK = 0,
  BIODSP_ERR_INVALID_ARG = 1,
  BIODSP_ERR_NOMEM = 2,
  BIODSP_ERR_NOT_READY = 3
} biodsp_status;

typedef struct biodsp_bandpass biodsp_bandpass;
typedef struct biodsp_notch biodsp_notch;
typedef struct biodsp_artifact biodsp_artifact;
typedef struct biodsp_ecg biodsp_ecg;
typedef struct biodsp_emg biodsp_emg;
typedef struct biodsp_eeg biodsp_eeg;

typedef struct biodsp_ecg_sample {
  double filtered;
  double integrated;
  int32_t r_peak;
  int64_t r_index;
  double bpm;
  double rmssd_ms;
  double sdnn_ms;
  uint32_t artifacts;
  int64_t sample_index;
} biodsp_ecg_sample;

typedef struct biodsp_emg_sample {
  double filtered;
  double rectified;
  double envelope;
  int32_t active;
  int32_t onset;
  int32_t offset;
  uint32_t artifacts;
  int64_t sample_index;
} biodsp_emg_sample;

typedef struct biodsp_eeg_sample {
  double delta_abs;
  double theta_abs;
  double alpha_abs;
  double beta_abs;
  double gamma_abs;
  double delta_rel;
  double theta_rel;
  double alpha_rel;
  double beta_rel;
  double gamma_rel;
  int32_t spectrum_ready;
  uint32_t artifacts;
  int64_t sample_index;
} biodsp_eeg_sample;

/* First field of every config struct is struct_size. Call *_config_init first.
 * Fields are only ever appended. */
typedef struct biodsp_ecg_config {
  size_t struct_size;
  double fs;
  double low_hz;
  double high_hz;
  int order;
  int enable_notch;
  double notch_hz;
  double notch_q;
  double rail;
  double flatline_eps;
} biodsp_ecg_config;

typedef struct biodsp_emg_config {
  size_t struct_size;
  double fs;
  double low_hz;
  double high_hz;
  int order;
  int enable_notch;
  double notch_hz;
  double notch_q;
  double rms_window_s;
  double threshold;
  double onset_s;
  double offset_s;
  double rail;
  double flatline_eps;
} biodsp_emg_config;

typedef struct biodsp_eeg_config {
  size_t struct_size;
  double fs;
  int window;
  int hop;
  double rail;
  double flatline_eps;
} biodsp_eeg_config;

/* Frozen v1.0 sizes. Later versions may append fields after flatline_eps. */
#define BIODSP_ECG_CONFIG_V1_0_SIZE \
  (offsetof(biodsp_ecg_config, flatline_eps) + sizeof(double))
#define BIODSP_EMG_CONFIG_V1_0_SIZE \
  (offsetof(biodsp_emg_config, flatline_eps) + sizeof(double))
#define BIODSP_EEG_CONFIG_V1_0_SIZE \
  (offsetof(biodsp_eeg_config, flatline_eps) + sizeof(double))

BIODSP_API const char* biodsp_version(void);

BIODSP_API biodsp_status biodsp_bandpass_create(biodsp_bandpass** out, double fs, double low_hz,
                                                double high_hz, int order);
BIODSP_API void biodsp_bandpass_destroy(biodsp_bandpass* h);
BIODSP_API biodsp_status biodsp_bandpass_reset(biodsp_bandpass* h);
BIODSP_API double biodsp_bandpass_process(biodsp_bandpass* h, double x);
BIODSP_API biodsp_status biodsp_bandpass_process_block(biodsp_bandpass* h, const double* in,
                                                       double* out, size_t n);

BIODSP_API biodsp_status biodsp_notch_create(biodsp_notch** out, double fs, double f0_hz, double q);
BIODSP_API void biodsp_notch_destroy(biodsp_notch* h);
BIODSP_API biodsp_status biodsp_notch_reset(biodsp_notch* h);
BIODSP_API double biodsp_notch_process(biodsp_notch* h, double x);
BIODSP_API biodsp_status biodsp_notch_process_block(biodsp_notch* h, const double* in, double* out,
                                                    size_t n);

BIODSP_API biodsp_status biodsp_artifact_create(biodsp_artifact** out, size_t window, double rail,
                                                double flatline_eps);
BIODSP_API void biodsp_artifact_destroy(biodsp_artifact* h);
BIODSP_API biodsp_status biodsp_artifact_reset(biodsp_artifact* h);
BIODSP_API uint32_t biodsp_artifact_process(biodsp_artifact* h, double x);

BIODSP_API biodsp_status biodsp_ecg_config_init(biodsp_ecg_config* cfg, size_t struct_size);
BIODSP_API biodsp_status biodsp_ecg_create(biodsp_ecg** out, double fs, int enable_notch,
                                           double notch_hz);
BIODSP_API biodsp_status biodsp_ecg_create_with_config(biodsp_ecg** out, const biodsp_ecg_config* cfg);
BIODSP_API void biodsp_ecg_destroy(biodsp_ecg* h);
BIODSP_API biodsp_status biodsp_ecg_reset(biodsp_ecg* h);
BIODSP_API biodsp_status biodsp_ecg_process(biodsp_ecg* h, double x, biodsp_ecg_sample* out);
BIODSP_API int biodsp_ecg_notch_active(const biodsp_ecg* h);

BIODSP_API biodsp_status biodsp_emg_config_init(biodsp_emg_config* cfg, size_t struct_size);
BIODSP_API biodsp_status biodsp_emg_create(biodsp_emg** out, double fs, double threshold,
                                           int enable_notch, double notch_hz);
BIODSP_API biodsp_status biodsp_emg_create_with_config(biodsp_emg** out, const biodsp_emg_config* cfg);
BIODSP_API void biodsp_emg_destroy(biodsp_emg* h);
BIODSP_API biodsp_status biodsp_emg_reset(biodsp_emg* h);
BIODSP_API biodsp_status biodsp_emg_process(biodsp_emg* h, double x, biodsp_emg_sample* out);
BIODSP_API int biodsp_emg_notch_active(const biodsp_emg* h);

BIODSP_API biodsp_status biodsp_eeg_config_init(biodsp_eeg_config* cfg, size_t struct_size);
BIODSP_API biodsp_status biodsp_eeg_create(biodsp_eeg** out, double fs, int window, int hop);
BIODSP_API biodsp_status biodsp_eeg_create_with_config(biodsp_eeg** out, const biodsp_eeg_config* cfg);
BIODSP_API void biodsp_eeg_destroy(biodsp_eeg* h);
BIODSP_API biodsp_status biodsp_eeg_reset(biodsp_eeg* h);
BIODSP_API biodsp_status biodsp_eeg_process(biodsp_eeg* h, double x, biodsp_eeg_sample* out);

#ifdef __cplusplus
}
#endif

#endif /* BIODSP_C_H */
