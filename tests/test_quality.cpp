#include "harness.hpp"

#include "biodsp/biodsp.hpp"
#include "biodsp/biodsp_c.h"

#include <cmath>

namespace {

struct Rig {
  biodsp::EcgPipeline p;
  biodsp::EcgPipelineF pf;
  biodsp::SyntheticEcg gen;
  biodsp::Lcg rng{7};
  double fs;

  explicit Rig(double rate) : fs(rate) {
    biodsp::EcgConfig cfg;
    cfg.fs = rate;
    biodsp::SyntheticEcgConfig sc;
    sc.fs = rate;
    EXPECT_TRUE(p.configure(cfg) && pf.configure(cfg) && gen.configure(sc));
  }
  void feed(double x) {
    (void)p.process(x);
    (void)pf.process(static_cast<float>(x));
  }
  void ecg(double seconds, double noise, double gain = 1.0) {
    for (int i = 0; i < static_cast<int>(seconds * fs); ++i) feed(gain * gen.next() + noise * rng.normal());
  }
  void noise(double seconds, double level) {
    for (int i = 0; i < static_cast<int>(seconds * fs); ++i) feed(level * rng.normal());
  }
};

}  // namespace

int test_quality() {
  const int start = g_failures;

  for (const double fs : {125.0, 250.0, 360.0, 1000.0, 2000.0}) {
    Rig r(fs);
    EXPECT_EQ(r.p.quality(), 0.0);
    r.ecg(1.5, 0.0);
    EXPECT_EQ(r.p.quality(), 0.0);  // still learning
    r.ecg(18.5, 0.0);
    EXPECT_TRUE(r.p.quality() > 0.9);
    EXPECT_NEAR(static_cast<double>(r.pf.quality()), r.p.quality(), 1e-3);

    // A smaller or inverted signal is as good; buried in noise it is not.
    r.ecg(20.0, 0.0, -0.4);
    EXPECT_TRUE(r.p.quality() > 0.9);
  }

  // Noise in the QRS band, then recovery.
  {
    Rig r(250.0);
    r.ecg(20.0, 0.0);
    r.ecg(20.0, 1.5);
    EXPECT_TRUE(r.p.quality() < 0.3);
    r.ecg(30.0, 0.0);
    EXPECT_TRUE(r.p.quality() > 0.9);
  }
  // An attached lead without a heartbeat: false beats appear, and must score low.
  {
    Rig r(250.0);
    r.ecg(20.0, 0.01);
    int false_beats = 0;
    double worst = 0.0;
    for (int i = 0; i < 60 * 250; ++i) {
      const bool beat = r.p.process(0.01 * r.rng.normal()).r_peak;
      if (i > 6 * 250) {
        false_beats += beat ? 1 : 0;
        if (i > 20 * 250) worst = std::max(worst, r.p.quality());
      }
    }
    EXPECT_TRUE(false_beats > 10);
    EXPECT_TRUE(worst < 0.5);
  }
  // Detached lead: 0 once it has been flat for 2 s, and again after reset().
  {
    Rig r(250.0);
    r.ecg(20.0, 0.0);
    for (int i = 0; i < 510; ++i) r.feed(0.3);
    EXPECT_EQ(r.p.quality(), 0.0);
    r.ecg(20.0, 0.0);
    EXPECT_TRUE(r.p.quality() > 0.9);
    r.p.reset();
    EXPECT_EQ(r.p.quality(), 0.0);
  }
  // C API.
  {
    biodsp_ecg* h = nullptr;
    EXPECT_EQ(biodsp_ecg_create(&h, 250.0, 1, 50.0), BIODSP_OK);
    Rig r(250.0);
    biodsp_ecg_sample s;
    for (int i = 0; i < 5000; ++i) {
      const double x = r.gen.next();
      r.feed(x);
      EXPECT_EQ(biodsp_ecg_process(h, x, &s), BIODSP_OK);
    }
    EXPECT_NEAR(biodsp_ecg_quality(h), r.p.quality(), 0.0);
    EXPECT_EQ(biodsp_ecg_quality(nullptr), 0.0);
    biodsp_ecg_destroy(h);
  }
  return g_failures - start;
}
