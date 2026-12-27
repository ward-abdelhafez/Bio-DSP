#include "harness.hpp"

#include "biodsp/biodsp_c.h"

#include <cmath>
#include <cstdint>
#include <cstring>

int test_c_api() {
  const int start = g_failures;
  EXPECT_TRUE(std::strcmp(biodsp_version(), "1.2.1") == 0);

  biodsp_bandpass* bp = nullptr;
  EXPECT_EQ(biodsp_bandpass_create(&bp, 250.0, 5.0, 15.0, 2), BIODSP_OK);
  EXPECT_TRUE(bp != nullptr);
  double y = 0.0;
  for (int i = 0; i < 50; ++i) {
    y = biodsp_bandpass_process(bp, std::sin(0.2 * i));
    EXPECT_TRUE(std::isfinite(y));
  }
  double in[4] = {0.1, 0.2, 0.3, 0.4};
  double out[4] = {};
  EXPECT_EQ(biodsp_bandpass_process_block(bp, in, out, 4), BIODSP_OK);
  biodsp_bandpass_destroy(bp);

  biodsp_notch* nt = nullptr;
  EXPECT_EQ(biodsp_notch_create(&nt, 250.0, 50.0, 30.0), BIODSP_OK);
  EXPECT_TRUE(std::isfinite(biodsp_notch_process(nt, 0.3)));
  biodsp_notch_destroy(nt);

  biodsp_artifact* ar = nullptr;
  EXPECT_EQ(biodsp_artifact_create(&ar, 16, 1.0, 1e-9), BIODSP_OK);
  EXPECT_TRUE((biodsp_artifact_process(ar, 2.0) & 1u) != 0);
  biodsp_artifact_destroy(ar);
  ar = reinterpret_cast<biodsp_artifact*>(static_cast<std::uintptr_t>(1));
  EXPECT_EQ(biodsp_artifact_create(&ar, 2, 1.0, 1e-9), BIODSP_ERR_INVALID_ARG);
  EXPECT_TRUE(ar == nullptr);

  biodsp_ecg* ecg = nullptr;
  EXPECT_EQ(biodsp_ecg_create(&ecg, 250.0, 1, 50.0), BIODSP_OK);
  biodsp_ecg_sample es{};
  EXPECT_EQ(biodsp_ecg_process(ecg, 0.1, &es), BIODSP_OK);
  EXPECT_TRUE(std::isfinite(es.filtered));
  biodsp_ecg_destroy(ecg);

  biodsp_emg* emg = nullptr;
  EXPECT_EQ(biodsp_emg_create(&emg, 1000.0, 0.05, 1, 50.0), BIODSP_OK);
  biodsp_emg_sample ms{};
  EXPECT_EQ(biodsp_emg_process(emg, 0.1, &ms), BIODSP_OK);
  EXPECT_TRUE(std::isfinite(ms.envelope));
  biodsp_emg_destroy(emg);

  biodsp_eeg* eeg = nullptr;
  EXPECT_EQ(biodsp_eeg_create(&eeg, 256.0, 256, 128), BIODSP_OK);
  biodsp_eeg_sample gs{};
  for (int i = 0; i < 300; ++i) {
    EXPECT_EQ(biodsp_eeg_process(eeg, std::sin(0.1 * i), &gs), BIODSP_OK);
  }
  EXPECT_TRUE(gs.sample_index == 299);
  biodsp_eeg_destroy(eeg);

  EXPECT_EQ(biodsp_bandpass_create(nullptr, 250.0, 5.0, 15.0, 2), BIODSP_ERR_INVALID_ARG);
  EXPECT_EQ(biodsp_ecg_process(nullptr, 0.0, &es), BIODSP_ERR_INVALID_ARG);
  return g_failures - start;
}
