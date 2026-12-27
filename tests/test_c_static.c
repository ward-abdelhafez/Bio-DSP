/* Every handle in caller memory, library built with BIODSP_C_NO_HEAP. Also run on the
 * emulated microcontrollers by validate_mcu.py. */
#include "biodsp/biodsp_c.h"

#include <math.h>
#include <stdio.h>
#include <string.h>

static int failures = 0;

#define CHECK(cond)                                         \
  do {                                                      \
    if (!(cond)) {                                          \
      printf("%s:%d failed: %s\n", __FILE__, __LINE__, #cond); \
      ++failures;                                           \
    }                                                       \
  } while (0)

#define PI 3.14159265358979323846

static BIODSP_STORAGE(bp_mem, BIODSP_BANDPASS_STORAGE_SIZE);
static BIODSP_STORAGE(notch_mem, BIODSP_NOTCH_STORAGE_SIZE);
static BIODSP_STORAGE(art_mem, BIODSP_ARTIFACT_STORAGE_SIZE);
static BIODSP_STORAGE(ecg_mem, BIODSP_ECG_STORAGE_SIZE);
static BIODSP_STORAGE(emg_mem, BIODSP_EMG_STORAGE_SIZE);
static BIODSP_STORAGE(eeg_mem, BIODSP_EEG_STORAGE_SIZE(1024));

/* One narrow pulse per second at 250 Hz. */
static double pulse(int i) {
  const double d = (i % 250) - 100;
  return exp(-d * d / 8.0);
}

static void test_ecg(void) {
  biodsp_ecg_config cfg;
  biodsp_ecg_sample s;
  biodsp_ecg_hrv hrv;
  biodsp_ecg* h = NULL;
  int i, run;
  CHECK(biodsp_ecg_config_init(&cfg, sizeof cfg) == BIODSP_OK);
  CHECK(biodsp_ecg_size() <= sizeof ecg_mem);

  /* Dirty memory, then the same memory again after destroy. */
  memset(&ecg_mem, 0xa5, sizeof ecg_mem);
  for (run = 0; run < 2; ++run) {
    int beats = 0;
    CHECK(biodsp_ecg_create_in(&h, &ecg_mem, biodsp_ecg_size(), &cfg) == BIODSP_OK);
    if (h == NULL) return;
    CHECK((void*)h == (void*)&ecg_mem);
    for (i = 0; i < 5000; ++i) {
      CHECK(biodsp_ecg_process(h, pulse(i), &s) == BIODSP_OK);
      if (s.r_peak) {
        const long off = (long)(s.r_index % 250) - 100;
        CHECK(off >= -2 && off <= 2);
        ++beats;
      }
    }
    CHECK(beats >= 16 && beats <= 20);
    CHECK(fabs(s.bpm - 60.0) < 1.0);
    CHECK(biodsp_ecg_get_hrv(h, &hrv, sizeof hrv) == BIODSP_OK);
    CHECK(hrv.nn_count == hrv.rr_count && hrv.nn_count >= 15 && hrv.rmssd_ms < 5.0);

    CHECK(biodsp_ecg_quality(h) > 0.9 && biodsp_ecg_quality(NULL) == 0.0);

    /* Values outside the input range are flagged, in float builds too. */
    CHECK(biodsp_ecg_process(h, 1e300, &s) == BIODSP_OK && (s.artifacts & 4u) != 0);
    CHECK(biodsp_ecg_process(h, 4294967296.0 * (1.0 + 1e-12), &s) == BIODSP_OK &&
          (s.artifacts & 4u) != 0);
    CHECK(biodsp_ecg_process(h, 0.0, &s) == BIODSP_OK && (s.artifacts & 4u) == 0);
    CHECK(biodsp_ecg_reset(h) == BIODSP_OK);
    biodsp_ecg_destroy(h);
  }

  h = (biodsp_ecg*)(void*)&ecg_mem;
  CHECK(biodsp_ecg_create_in(&h, &ecg_mem, biodsp_ecg_size() - 1, &cfg) == BIODSP_ERR_NOMEM);
  CHECK(h == NULL);
  CHECK(biodsp_ecg_create_in(&h, ecg_mem.data + 1, sizeof ecg_mem - 1, &cfg) ==
        BIODSP_ERR_INVALID_ARG);
  CHECK(biodsp_ecg_create_in(&h, NULL, sizeof ecg_mem, &cfg) == BIODSP_ERR_INVALID_ARG);
  CHECK(biodsp_ecg_create_in(NULL, &ecg_mem, sizeof ecg_mem, &cfg) == BIODSP_ERR_INVALID_ARG);
  CHECK(biodsp_ecg_create_in(&h, &ecg_mem, sizeof ecg_mem, NULL) == BIODSP_ERR_INVALID_ARG);
  cfg.fs = BIODSP_C_ECG_MAX_FS + 1.0;
  CHECK(biodsp_ecg_create_in(&h, &ecg_mem, sizeof ecg_mem, &cfg) == BIODSP_ERR_INVALID_ARG);
  cfg.fs = -1.0;
  CHECK(biodsp_ecg_create_in(&h, &ecg_mem, sizeof ecg_mem, &cfg) == BIODSP_ERR_INVALID_ARG);
  CHECK(h == NULL);
}

static void test_emg(void) {
  biodsp_emg_config cfg;
  biodsp_emg_sample s;
  biodsp_emg* h = NULL;
  int i;
  CHECK(biodsp_emg_config_init(&cfg, sizeof cfg) == BIODSP_OK);
  cfg.threshold = 0.1;
  CHECK(biodsp_emg_create_in(&h, &emg_mem, sizeof emg_mem, &cfg) == BIODSP_OK);
  if (h == NULL) return;
  for (i = 0; i < 3000; ++i) {
    CHECK(biodsp_emg_process(h, sin(2.0 * PI * 100.0 * i / 1000.0), &s) == BIODSP_OK);
  }
  CHECK(fabs(s.envelope - sqrt(0.5)) < 0.01);
  CHECK(s.active == 1);
  biodsp_emg_destroy(h);
  cfg.fs = BIODSP_C_EMG_MAX_FS + 1.0;
  CHECK(biodsp_emg_create_in(&h, &emg_mem, sizeof emg_mem, &cfg) == BIODSP_ERR_INVALID_ARG);
}

static void test_eeg(void) {
  int window;
  for (window = 128; window <= 1024; window *= 2) {
    biodsp_eeg_config cfg;
    biodsp_eeg_sample s;
    biodsp_eeg* h = NULL;
    int i, spectra = 0;
    CHECK(biodsp_eeg_config_init(&cfg, sizeof cfg) == BIODSP_OK);
    cfg.window = window;
    CHECK(biodsp_eeg_size(window) <= BIODSP_EEG_STORAGE_SIZE((size_t)window));
    CHECK(biodsp_eeg_create_in(&h, &eeg_mem, biodsp_eeg_size(window) - 1, &cfg) == BIODSP_ERR_NOMEM);
    CHECK(biodsp_eeg_create_in(&h, &eeg_mem, biodsp_eeg_size(window), &cfg) == BIODSP_OK);
    if (h == NULL) return;
    for (i = 0; i < 2 * window; ++i) {
      CHECK(biodsp_eeg_process(h, sin(2.0 * PI * 10.0 * i / cfg.fs), &s) == BIODSP_OK);
      spectra += s.spectrum_ready;
    }
    CHECK(spectra >= 2);
    CHECK(s.alpha_rel > 0.9);
    CHECK(biodsp_eeg_reset(h) == BIODSP_OK);
    biodsp_eeg_destroy(h);
    cfg.fs = BIODSP_C_EEG_MAX_FS + 1.0;
    CHECK(biodsp_eeg_create_in(&h, &eeg_mem, sizeof eeg_mem, &cfg) == BIODSP_ERR_INVALID_ARG);
  }
  CHECK(biodsp_eeg_size(200) == 0);
}

static void test_filters(void) {
  biodsp_bandpass* bp = NULL;
  biodsp_notch* notch = NULL;
  biodsp_artifact* art = NULL;
  double block[8] = {1, 1, 1, 1, 1, 1, 1, 1};
  double peak_bp = 0.0, peak_notch = 0.0;
  uint32_t flags = 0;
  int i;
  CHECK(biodsp_bandpass_size() <= sizeof bp_mem && biodsp_notch_size() <= sizeof notch_mem &&
        biodsp_artifact_size() <= sizeof art_mem);
  CHECK(biodsp_bandpass_create_in(&bp, &bp_mem, sizeof bp_mem, 250.0, 5.0, 15.0, 2) == BIODSP_OK);
  CHECK(biodsp_notch_create_in(&notch, &notch_mem, sizeof notch_mem, 250.0, 50.0, 30.0) == BIODSP_OK);
  CHECK(biodsp_artifact_create_in(&art, &art_mem, sizeof art_mem, 64, 5.0, 1e-6) == BIODSP_OK);
  if (bp == NULL || notch == NULL || art == NULL) return;
  for (i = 0; i < 2500; ++i) {
    const double a = fabs(biodsp_bandpass_process(bp, sin(2.0 * PI * 9.0 * i / 250.0)));
    const double b = fabs(biodsp_notch_process(notch, sin(2.0 * PI * 50.0 * i / 250.0)));
    flags = biodsp_artifact_process(art, 1.0);
    if (i > 2000 && a > peak_bp) peak_bp = a;
    if (i > 2000 && b > peak_notch) peak_notch = b;
  }
  CHECK(fabs(peak_bp - 1.0) < 0.03);
  CHECK(peak_notch < 1e-3);
  CHECK(flags == 2u);
  CHECK(biodsp_artifact_process(art, 6.0) == 1u);
  CHECK(biodsp_artifact_process(art, -1e300) == 4u);
  CHECK(biodsp_bandpass_process_block(bp, block, block, 8) == BIODSP_OK);
  biodsp_bandpass_destroy(bp);
  biodsp_notch_destroy(notch);
  biodsp_artifact_destroy(art);
  biodsp_ecg_destroy(NULL);
  biodsp_eeg_destroy(NULL);
}

int main(void) {
  test_ecg();
  test_emg();
  test_eeg();
  test_filters();
  printf("c_static failures=%d\n", failures);
  return failures != 0;
}
