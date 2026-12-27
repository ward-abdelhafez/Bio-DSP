#include "biodsp/biodsp_c.h"

#include <stdio.h>

static int fail(const char* msg) {
  fprintf(stderr, "C99 test failed: %s\n", msg);
  return 1;
}

int main(void) {
  if (biodsp_version() == NULL || biodsp_version()[0] != '1') {
    return fail("version");
  }

  biodsp_bandpass* bp = NULL;
  if (biodsp_bandpass_create(&bp, 250.0, 5.0, 15.0, 2) != BIODSP_OK || bp == NULL) {
    return fail("bandpass create");
  }
  (void)biodsp_bandpass_process(bp, 0.25);
  biodsp_bandpass_destroy(bp);

  biodsp_artifact* ar = (biodsp_artifact*)(void*)0x1;
  if (biodsp_artifact_create(&ar, 4, 1.0, 1e-9) != BIODSP_ERR_INVALID_ARG) {
    return fail("artifact invalid window status");
  }
  if (ar != NULL) {
    return fail("artifact invalid window left pointer");
  }

  biodsp_ecg_config ecfg;
  if (biodsp_ecg_config_init(&ecfg, sizeof(ecfg)) != BIODSP_OK) {
    return fail("ecg config init");
  }
  if (ecfg.struct_size != sizeof(ecfg) || ecfg.rail != 5.0) {
    return fail("ecg config init");
  }
  ecfg.rail = 2048.0;
  ecfg.notch_hz = 60.0;
  ecfg.fs = 128.0;
  biodsp_ecg* ecg = NULL;
  if (biodsp_ecg_create_with_config(&ecg, &ecfg) != BIODSP_OK) {
    return fail("ecg create_with_config");
  }
  if (!biodsp_ecg_notch_active(ecg)) {
    biodsp_ecg_destroy(ecg);
    return fail("60 Hz notch at fs=128 should be active");
  }
  biodsp_ecg_sample es;
  if (biodsp_ecg_process(ecg, 100.0, &es) != BIODSP_OK) {
    biodsp_ecg_destroy(ecg);
    return fail("ecg process");
  }
  if ((es.artifacts & 1u) != 0) {
    biodsp_ecg_destroy(ecg);
    return fail("rail 2048 should not flag 100 as saturated");
  }
  biodsp_ecg_destroy(ecg);

  biodsp_emg_config mcfg;
  if (biodsp_emg_config_init(&mcfg, sizeof(mcfg)) != BIODSP_OK) {
    return fail("emg config init");
  }
  mcfg.rail = 5000.0;
  mcfg.threshold = 0.1;
  biodsp_emg* emg = NULL;
  if (biodsp_emg_create_with_config(&emg, &mcfg) != BIODSP_OK) {
    return fail("emg create_with_config");
  }
  biodsp_emg_sample ms;
  if (biodsp_emg_process(emg, 10.0, &ms) != BIODSP_OK) {
    biodsp_emg_destroy(emg);
    return fail("emg process");
  }
  biodsp_emg_destroy(emg);

  biodsp_eeg_config gcfg;
  if (biodsp_eeg_config_init(&gcfg, sizeof(gcfg)) != BIODSP_OK) {
    return fail("eeg config init");
  }
  gcfg.window = 128;
  gcfg.hop = 64;
  biodsp_eeg* eeg = NULL;
  if (biodsp_eeg_create_with_config(&eeg, &gcfg) != BIODSP_OK) {
    return fail("eeg create_with_config");
  }
  biodsp_eeg_sample gs;
  if (biodsp_eeg_process(eeg, 0.1, &gs) != BIODSP_OK) {
    biodsp_eeg_destroy(eeg);
    return fail("eeg process");
  }
  biodsp_eeg_destroy(eeg);

  /* Existing create helpers must keep working. */
  if (biodsp_ecg_create(&ecg, 250.0, 1, 50.0) != BIODSP_OK) {
    return fail("legacy ecg create");
  }
  biodsp_ecg_destroy(ecg);
  return 0;
}
