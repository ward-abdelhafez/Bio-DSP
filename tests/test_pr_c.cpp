#include "harness.hpp"

#include "biodsp/biodsp.hpp"
#include "biodsp/biodsp_c.h"

#include <cmath>
#include <cstdint>
#include <cstring>
#include <limits>

int test_pr_c() {
  const int start = g_failures;

  // Failed bandpass reconfigure must bypass, not keep the old cascade.
  biodsp::ButterworthBandpass bp;
  EXPECT_TRUE(bp.configure(250.0, 5.0, 15.0, 4));
  for (int i = 0; i < 40; ++i) {
    (void)bp.process(std::sin(0.2 * i));
  }
  EXPECT_TRUE(!bp.configure(250.0, 40.0, 10.0, 4));
  EXPECT_TRUE(!bp.ready());
  EXPECT_NEAR(bp.process(0.37), 0.37, 0.0);

  // Notch must reject Inf sample rate.
  biodsp::NotchFilter notch;
  EXPECT_TRUE(!notch.configure(std::numeric_limits<double>::infinity(), 50.0, 30.0));
  EXPECT_TRUE(!notch.ready());

  // 60 Hz notch at fs = 128 must stay active.
  biodsp::EcgPipeline ecg;
  biodsp::EcgConfig ec;
  ec.fs = 128.0;
  ec.enable_notch = true;
  ec.notch_hz = 60.0;
  EXPECT_TRUE(ecg.configure(ec));
  EXPECT_TRUE(ecg.notch_active());

  biodsp::EmgPipeline emg;
  biodsp::EmgConfig mc;
  mc.fs = 128.0;
  mc.high_hz = 50.0;
  mc.enable_notch = true;
  mc.notch_hz = 60.0;
  EXPECT_TRUE(emg.configure(mc));
  EXPECT_TRUE(emg.notch_active());

  // Negative EMG durations are rejected before llround.
  mc.rms_window_s = -0.1;
  EXPECT_TRUE(!emg.configure(mc));

  // Configurable rail: ADC counts must not look saturated at the default 5.0.
  ec.fs = 250.0;
  ec.notch_hz = 50.0;
  ec.rail = 2048.0;
  EXPECT_TRUE(ecg.configure(ec));
  const auto sample = ecg.process(100.0);
  EXPECT_EQ(sample.artifacts & biodsp::kArtifactSaturation, 0u);

  // C artifact create clears *out before rejecting the window.
  biodsp_artifact* ar = reinterpret_cast<biodsp_artifact*>(static_cast<std::uintptr_t>(1));
  EXPECT_EQ(biodsp_artifact_create(&ar, 3, 1.0, 1e-9), BIODSP_ERR_INVALID_ARG);
  EXPECT_TRUE(ar == nullptr);

  biodsp_ecg_config cfg;
  EXPECT_EQ(biodsp_ecg_config_init(&cfg, sizeof(cfg)), BIODSP_OK);
  EXPECT_EQ(cfg.struct_size, sizeof(cfg));
  cfg.rail = 4096.0;
  biodsp_ecg* h = nullptr;
  EXPECT_EQ(biodsp_ecg_create_with_config(&h, &cfg), BIODSP_OK);
  biodsp_ecg_sample cs{};
  EXPECT_EQ(biodsp_ecg_process(h, 50.0, &cs), BIODSP_OK);
  EXPECT_EQ(cs.artifacts & 1u, 0u);
  biodsp_ecg_destroy(h);

  // Default notch must not make low sample rates fail configure().
  for (double fs : {50.0, 100.0, 120.0, 128.0}) {
    biodsp::EcgPipeline p;
    biodsp::EcgConfig c;
    c.fs = fs;
    EXPECT_TRUE(p.configure(c));
    if (c.notch_hz < 0.5 * fs) {
      EXPECT_TRUE(p.notch_active());
    } else {
      EXPECT_TRUE(!p.notch_active());
    }

    biodsp::EmgPipeline m;
    biodsp::EmgConfig mc2;
    mc2.fs = fs;
    EXPECT_TRUE(m.configure(mc2));
    if (mc2.notch_hz < 0.5 * fs) {
      EXPECT_TRUE(m.notch_active());
    } else {
      EXPECT_TRUE(!m.notch_active());
    }
  }

  biodsp::EcgConfig bad = {};
  bad.fs = 250.0;
  bad.enable_notch = true;
  bad.notch_hz = 0.0;
  EXPECT_TRUE(!ecg.configure(bad));
  bad.notch_hz = -50.0;
  EXPECT_TRUE(!ecg.configure(bad));
  bad.notch_hz = std::numeric_limits<double>::infinity();
  EXPECT_TRUE(!ecg.configure(bad));
  bad.notch_hz = std::numeric_limits<double>::quiet_NaN();
  EXPECT_TRUE(!ecg.configure(bad));

  // config_init must not write past the caller-provided size.
  unsigned char buf[sizeof(biodsp_ecg_config) + 8];
  std::memset(buf, 0x5a, sizeof(buf));
  auto* partial = reinterpret_cast<biodsp_ecg_config*>(buf);
  EXPECT_EQ(biodsp_ecg_config_init(partial, sizeof(size_t) + sizeof(double)), BIODSP_OK);
  EXPECT_EQ(buf[sizeof(size_t) + sizeof(double)], 0x5a);
  EXPECT_EQ(biodsp_ecg_config_init(nullptr, sizeof(cfg)), BIODSP_ERR_INVALID_ARG);

  // A v1.0-sized config is accepted; a short one is not.
  biodsp_ecg_config short_cfg;
  EXPECT_EQ(biodsp_ecg_config_init(&short_cfg, sizeof(short_cfg)), BIODSP_OK);
  short_cfg.struct_size = BIODSP_ECG_CONFIG_V1_0_SIZE - 1;
  biodsp_ecg* bad_h = nullptr;
  EXPECT_EQ(biodsp_ecg_create_with_config(&bad_h, &short_cfg), BIODSP_ERR_INVALID_ARG);
  EXPECT_TRUE(bad_h == nullptr);

  return g_failures - start;
}
