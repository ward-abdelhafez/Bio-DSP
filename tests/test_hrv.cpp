#include "harness.hpp"

#include "biodsp/biodsp.hpp"
#include "biodsp/biodsp_c.h"

#include <cmath>
#include <vector>

namespace {

constexpr std::uint32_t kAllLinked = 0xffffffffu;
constexpr double kPi = 3.14159265358979323846;

biodsp::EcgHrv hrv_of(const std::vector<double>& rr, std::uint32_t follows = kAllLinked) {
  return biodsp::nn_hrv(rr.data(), rr.size(), follows);
}

double plain_rmssd(const std::vector<double>& rr) {
  double s = 0.0;
  for (std::size_t i = 1; i < rr.size(); ++i) s += (rr[i] - rr[i - 1]) * (rr[i] - rr[i - 1]);
  return std::sqrt(s / static_cast<double>(rr.size() - 1));
}

// ECG with a narrow pulse at each listed sample.
double pulses(const std::vector<int>& r, int i) {
  double x = 0.0;
  for (const int c : r) {
    if (std::abs(i - c) < 20) x += std::exp(-(i - c) * (i - c) / 8.0);
  }
  return x;
}

}  // namespace

int test_hrv() {
  const int start = g_failures;
  std::vector<double> base(32);
  for (std::size_t i = 0; i < base.size(); ++i) base[i] = i % 2 == 0 ? 790.0 : 810.0;

  // Nothing to reject: same as the plain statistic.
  {
    const auto v = hrv_of(base);
    EXPECT_EQ(v.rr_count, 32);
    EXPECT_EQ(v.nn_count, 32);
    EXPECT_EQ(v.nn_pairs, 31);
    EXPECT_NEAR(v.rmssd_ms, 20.0, 1e-9);
    EXPECT_NEAR(v.mean_nn_ms, 800.0, 1e-9);
    EXPECT_NEAR(v.sdnn_ms, 10.0 * std::sqrt(32.0 / 31.0), 1e-9);
  }
  // Early beat with compensatory pause (large and mild), missed beat, extra beat; at
  // every position, ends of the window included.
  const double cases[][2] = {{500.0, 1100.0}, {670.0, 930.0}, {1600.0, 0.0}, {300.0, 500.0}};
  for (const auto& c : cases) {
    for (std::size_t at = 0; at + 1 < base.size(); ++at) {
      auto rr = base;
      rr[at] = c[0];
      if (c[1] > 0.0) rr[at + 1] = c[1];
      const auto v = hrv_of(rr);
      EXPECT_EQ(v.nn_count, c[1] > 0.0 ? 30 : 31);
      EXPECT_NEAR(v.rmssd_ms, 20.0, 1e-9);
      EXPECT_TRUE(plain_rmssd(rr) > 40.0);
    }
  }
  // Breathing swings RR by +/-12 % over four beats, and a slow drift by 40 %: both real.
  {
    std::vector<double> rsa(32), drift(32);
    for (std::size_t i = 0; i < rsa.size(); ++i) {
      const double k = static_cast<double>(i);
      rsa[i] = 1000.0 * (1.0 + 0.12 * std::sin(2.0 * kPi * k / 4.0 + 0.4));
      drift[i] = 1000.0 - 400.0 * k / 31.0;
    }
    EXPECT_EQ(hrv_of(rsa).nn_count, 32);
    EXPECT_NEAR(hrv_of(rsa).rmssd_ms, plain_rmssd(rsa), 1e-9);
    EXPECT_EQ(hrv_of(drift).nn_count, 32);
  }
  // No successive difference across a gap, and no early-beat pair either.
  {
    std::vector<double> rr(20, 800.0);
    for (std::size_t i = 10; i < rr.size(); ++i) rr[i] = 900.0;
    const std::uint32_t gap = kAllLinked & ~(1u << 9);  // rr[10] does not follow rr[9]
    EXPECT_NEAR(hrv_of(rr, gap).rmssd_ms, 0.0, 1e-12);
    EXPECT_EQ(hrv_of(rr, gap).nn_pairs, 18);
    EXPECT_TRUE(hrv_of(rr).rmssd_ms > 20.0);
  }
  // Irregularity: a few early beats, a drift or a gap do not count, bigeminy does.
  {
    EXPECT_NEAR(hrv_of(base).irregularity_bpm, 60000.0 / 790.0 - 60000.0 / 810.0, 1e-9);
    EXPECT_TRUE(!hrv_of(base).irregular);
    auto few = base;
    for (std::size_t at = 2; at < few.size(); at += 6) {
      few[at] = 500.0;
      few[at + 1] = 1100.0;
    }
    EXPECT_TRUE(!hrv_of(few).irregular);
    std::vector<double> bigeminy(32), below(32), above(32);
    for (std::size_t i = 0; i < 32; ++i) {
      bigeminy[i] = i % 2 == 0 ? 550.0 : 1050.0;
      below[i] = i % 2 == 0 ? 60000.0 / 72.0 : 60000.0 / 77.9;
      above[i] = i % 2 == 0 ? 60000.0 / 72.0 : 60000.0 / 78.1;
    }
    EXPECT_TRUE(hrv_of(bigeminy).irregular);
    EXPECT_NEAR(hrv_of(below).irregularity_bpm, 5.9, 1e-9);
    EXPECT_TRUE(!hrv_of(below).irregular);
    EXPECT_TRUE(hrv_of(above).irregular);
    // Fast and uneven: 5 % of RR, but 7 bpm. At a slow rate the same 5 % is ordinary.
    std::vector<double> fast(32), slow(32);
    for (std::size_t i = 0; i < 32; ++i) {
      fast[i] = i % 2 == 0 ? 439.0 : 461.0;
      slow[i] = i % 2 == 0 ? 975.0 : 1025.0;
    }
    EXPECT_TRUE(hrv_of(fast).irregular);
    EXPECT_TRUE(!hrv_of(slow).irregular);
    // Eight changes are needed, and changes across a gap are not used.
    const std::vector<double> eight(bigeminy.begin(), bigeminy.begin() + 8);
    const std::vector<double> nine(bigeminy.begin(), bigeminy.begin() + 9);
    EXPECT_NEAR(hrv_of(eight).irregularity_bpm, 0.0, 0.0);
    EXPECT_TRUE(hrv_of(nine).irregular);
    EXPECT_TRUE(!hrv_of(nine, kAllLinked & ~(1u << 4)).irregular);
  }
  // Too little data, and more intervals than the window holds.
  EXPECT_EQ(hrv_of({}).rr_count, 0);
  EXPECT_EQ(hrv_of({800.0, 810.0}).rmssd_ms, 0.0);
  EXPECT_TRUE(hrv_of({800.0, 810.0, 800.0}).rmssd_ms > 9.0);
  EXPECT_EQ(hrv_of(std::vector<double>(40, 800.0)).rr_count, 32);

  // Whole pipeline, C++ in both precisions and C: one early beat among regular ones,
  // then a detached lead.
  {
    const double fs = 250.0;
    std::vector<int> r;
    for (int k = 0; k < 40; ++k) r.push_back(200 + 200 * k);
    r[30] -= 70;
    biodsp::EcgPipeline p;
    biodsp::EcgPipelineF pf;
    biodsp_ecg* h = nullptr;
    biodsp::EcgConfig cfg;
    cfg.fs = fs;
    EXPECT_TRUE(p.configure(cfg) && pf.configure(cfg));
    EXPECT_EQ(biodsp_ecg_create(&h, fs, 1, 50.0), BIODSP_OK);
    EXPECT_EQ(p.hrv().rr_count, 0);
    biodsp::EcgSample last;
    biodsp_ecg_sample cs{};
    const auto feed = [&](double x) {
      last = p.process(x);
      (void)pf.process(static_cast<float>(x));
      EXPECT_EQ(biodsp_ecg_process(h, x, &cs), BIODSP_OK);
    };
    for (int i = 0; i < 8200; ++i) feed(pulses(r, i));
    const auto v = p.hrv();
    EXPECT_EQ(v.rr_count, 32);
    EXPECT_EQ(v.nn_count, 30);
    EXPECT_TRUE(last.rmssd_ms > 100.0);
    EXPECT_TRUE(v.rmssd_ms < 5.0);
    EXPECT_NEAR(v.mean_nn_ms, 800.0, 2.0);
    EXPECT_NEAR(pf.hrv().rmssd_ms, v.rmssd_ms, 1e-9);

    biodsp_ecg_hrv c;
    EXPECT_EQ(biodsp_ecg_get_hrv(h, &c, sizeof c), BIODSP_OK);
    EXPECT_EQ(c.nn_count, v.nn_count);
    EXPECT_EQ(c.nn_pairs, v.nn_pairs);
    EXPECT_NEAR(c.rmssd_ms, v.rmssd_ms, 0.0);
    EXPECT_NEAR(c.sdnn_ms, v.sdnn_ms, 0.0);
    EXPECT_NEAR(c.irregularity_bpm, v.irregularity_bpm, 0.0);
    EXPECT_EQ(c.irregular, 0);
    // A program built against v1.1 passes the shorter struct: nothing past it is written.
    c.irregularity_bpm = -1.0;
    c.irregular = -1;
    EXPECT_EQ(biodsp_ecg_get_hrv(h, &c, BIODSP_ECG_HRV_V1_1_SIZE), BIODSP_OK);
    EXPECT_EQ(c.nn_count, v.nn_count);
    EXPECT_NEAR(c.irregularity_bpm, -1.0, 0.0);
    EXPECT_EQ(c.irregular, -1);
    EXPECT_EQ(biodsp_ecg_get_hrv(h, &c, BIODSP_ECG_HRV_V1_1_SIZE - 1), BIODSP_ERR_INVALID_ARG);
    EXPECT_EQ(biodsp_ecg_get_hrv(nullptr, &c, sizeof c), BIODSP_ERR_INVALID_ARG);
    EXPECT_EQ(biodsp_ecg_get_hrv(h, nullptr, sizeof c), BIODSP_ERR_INVALID_ARG);

    // Lead off for 4 s, then beats again: the interval across the gap is not used.
    for (int i = 0; i < 1000; ++i) feed(0.25);
    for (int i = 0; i < 5800; ++i) feed(pulses(r, i % 200 + 200));
    EXPECT_EQ(p.hrv().nn_count, 32);
    EXPECT_EQ(p.hrv().nn_pairs, 30);
    EXPECT_TRUE(p.hrv().rmssd_ms < 5.0);
    EXPECT_TRUE(!p.hrv().irregular);

    // Uneven beats, as in atrial fibrillation, then steady ones again.
    std::vector<int> uneven{200};
    unsigned seed = 1;
    for (int k = 0; k < 40; ++k) {
      seed = seed * 1103515245u + 12345u;
      uneven.push_back(uneven.back() + 130 + static_cast<int>((seed >> 16) % 120u));
    }
    for (int i = 0; i < uneven.back() + 200; ++i) feed(pulses(uneven, i));
    EXPECT_TRUE(p.hrv().irregular && pf.hrv().irregular);
    EXPECT_EQ(biodsp_ecg_get_hrv(h, &c, sizeof c), BIODSP_OK);
    EXPECT_EQ(c.irregular, 1);
    for (int i = 0; i < 7400; ++i) feed(pulses(r, i % 200 + 200));
    EXPECT_TRUE(!p.hrv().irregular && !pf.hrv().irregular);

    p.reset();
    EXPECT_EQ(p.hrv().rr_count, 0);
    biodsp_ecg_destroy(h);
  }
  return g_failures - start;
}
