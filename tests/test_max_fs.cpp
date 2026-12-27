// A pipeline with a smaller MaxFs only stores less: same results, up to its limit.
#include "harness.hpp"

#include "biodsp/biodsp.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <type_traits>

namespace {

// Two template instantiations are separate machine code, which may fuse multiply-adds
// differently (SPEC.md 1.1). Without that hardware they must agree exactly.
#if defined(__FP_FAST_FMA) || defined(__ARM_FEATURE_FMA) || defined(__aarch64__)
constexpr bool kExact = false;
#else
constexpr bool kExact = true;
#endif

template <typename T>
bool same(T a, T b, double scale = 1.0) {
  if (kExact) return a == b;
  const double tol = std::is_same_v<T, float> ? 1.0e-4 : 1.0e-9;
  return std::abs(static_cast<double>(a) - static_cast<double>(b)) <=
         tol * std::max(scale, std::abs(static_cast<double>(a)));
}

// Clean signal with a corrupt sample, a dropout, and an offset step.
template <typename T>
T disturb(double x, int i, int n) {
  if (i == n / 4) return std::numeric_limits<T>::quiet_NaN();
  if (i > n / 2 && i < n / 2 + n / 8) return T(0.25);
  return static_cast<T>(i > 3 * n / 4 ? x + 2.0 : x);
}

template <typename T, std::size_t MaxFs>
void ecg(double fs) {
  auto a = std::make_unique<biodsp::BasicEcgPipeline<T>>();
  auto b = std::make_unique<biodsp::BasicEcgPipeline<T, MaxFs>>();
  biodsp::EcgConfig cfg;
  cfg.fs = fs;
  EXPECT_TRUE(a->configure(cfg));
  EXPECT_TRUE(b->configure(cfg));
  biodsp::SyntheticEcg gen;
  biodsp::SyntheticEcgConfig sc;
  sc.fs = fs;
  gen.configure(sc);
  const int n = static_cast<int>(40.0 * fs);
  int beats = 0;
  int bad = 0;
  for (int i = 0; i < n; ++i) {
    const T x = disturb<T>(gen.next(), i, n);
    const auto p = a->process(x);
    const auto q = b->process(x);
    beats += p.r_peak ? 1 : 0;
    bad += p.r_peak == q.r_peak && p.r_index == q.r_index && p.artifacts == q.artifacts &&
                   same(p.filtered, q.filtered) && same(p.integrated, q.integrated) &&
                   same(p.rmssd_ms, q.rmssd_ms)
               ? 0
               : 1;
  }
  EXPECT_TRUE(beats > 15);
  EXPECT_EQ(bad, 0);
}

template <typename T, std::size_t MaxFs>
void emg(double fs) {
  auto a = std::make_unique<biodsp::BasicEmgPipeline<T>>();
  auto b = std::make_unique<biodsp::BasicEmgPipeline<T, MaxFs>>();
  biodsp::EmgConfig cfg;
  cfg.fs = fs;
  EXPECT_TRUE(a->configure(cfg));
  EXPECT_TRUE(b->configure(cfg));
  biodsp::SyntheticEmg gen;
  biodsp::SyntheticEmgConfig sc;
  sc.fs = fs;
  gen.configure(sc);
  const int n = static_cast<int>(6.0 * fs);
  int bad = 0;
  int flat = 0;
  for (int i = 0; i < n; ++i) {
    const T x = disturb<T>(gen.next(), i, n);
    const auto p = a->process(x);
    const auto q = b->process(x);
    flat += (p.artifacts & biodsp::kArtifactFlatline) != 0 ? 1 : 0;
    bad += p.active == q.active && p.onset == q.onset && p.artifacts == q.artifacts &&
                   same(p.filtered, q.filtered) && same(p.envelope, q.envelope)
               ? 0
               : 1;
  }
  EXPECT_TRUE(flat > 0);
  EXPECT_EQ(bad, 0);
}

template <std::size_t Window, typename T, std::size_t MaxFs>
void eeg(double fs, std::size_t hop) {
  auto a = std::make_unique<biodsp::EegPipeline<Window, T>>();
  auto b = std::make_unique<biodsp::EegPipeline<Window, T, MaxFs>>();
  biodsp::EegConfig cfg;
  cfg.fs = fs;
  cfg.hop = hop;
  EXPECT_TRUE(a->configure(cfg));
  EXPECT_TRUE(b->configure(cfg));
  biodsp::SyntheticEeg gen;
  biodsp::SyntheticEegConfig sc;
  sc.fs = fs;
  gen.configure(sc);
  const int n = 10000;
  int spectra = 0;
  int flat = 0;
  int bad = 0;
  for (int i = 0; i < n; ++i) {
    const T x = disturb<T>(gen.next(), i, n);
    const auto p = a->process(x);
    const auto q = b->process(x);
    spectra += p.spectrum_ready ? 1 : 0;
    flat += (p.artifacts & biodsp::kArtifactFlatline) != 0 ? 1 : 0;
    const double total = static_cast<double>(p.bands.delta_abs + p.bands.theta_abs + p.bands.alpha_abs +
                                             p.bands.beta_abs + p.bands.gamma_abs);
    bad += p.spectrum_ready == q.spectrum_ready && p.artifacts == q.artifacts &&
                   same(p.bands.delta_abs, q.bands.delta_abs, total) &&
                   same(p.bands.alpha_abs, q.bands.alpha_abs, total) &&
                   same(p.bands.gamma_abs, q.bands.gamma_abs, total)
               ? 0
               : 1;
  }
  EXPECT_TRUE(spectra > 10);
  EXPECT_TRUE(flat > 0);
  EXPECT_EQ(bad, 0);
}

// Every rate up to the limit fits its buffers, and nothing above is accepted.
template <std::size_t MaxFs>
void limits() {
  auto e = std::make_unique<biodsp::BasicEcgPipeline<float, MaxFs>>();
  auto m = std::make_unique<biodsp::BasicEmgPipeline<float, MaxFs>>();
  auto g = std::make_unique<biodsp::EegPipeline<32, float, MaxFs>>();
  biodsp::EcgConfig ec;
  biodsp::EmgConfig mc;
  biodsp::EegConfig gc;
  int refused = 0;
  for (std::size_t half = 100; half <= 2 * MaxFs; ++half) {
    ec.fs = mc.fs = gc.fs = 0.5 * static_cast<double>(half);
    refused += e->configure(ec) ? 0 : 1;
    refused += m->configure(mc) ? 0 : 1;
    refused += g->configure(gc) ? 0 : 1;
  }
  EXPECT_EQ(refused, 0);
  ec.fs = mc.fs = gc.fs = static_cast<double>(MaxFs) + 0.01;
  EXPECT_TRUE(!e->configure(ec) && !e->ready());
  EXPECT_TRUE(!m->configure(mc) && !m->ready());
  EXPECT_TRUE(!g->configure(gc) && !g->ready());
}

template <typename T>
void all() {
  ecg<T, 250>(250.0);
  ecg<T, 360>(360.0);
  ecg<T, 360>(125.0);
  emg<T, 1000>(1000.0);
  emg<T, 1000>(500.0);
  eeg<256, T, 256>(256.0, 0);
  eeg<128, T, 500>(500.0, 37);   // flatline window longer than the FFT window
  eeg<32, T, 1000>(1000.0, 32);
  eeg<512, T, 256>(200.0, 100);
}

}  // namespace

int test_max_fs() {
  const int start = g_failures;
  all<double>();
  all<float>();
  limits<50>();
  limits<125>();
  limits<250>();
  limits<333>();
  limits<360>();
  limits<1000>();

  // An RMS window that does not fit is refused, not shortened.
  auto m = std::make_unique<biodsp::BasicEmgPipeline<float, 1000>>();
  biodsp::EmgConfig cfg;
  cfg.rms_window_s = 0.5;
  EXPECT_TRUE(m->configure(cfg));
  cfg.rms_window_s = 0.502;
  EXPECT_TRUE(!m->configure(cfg));

  EXPECT_TRUE(4 * sizeof(biodsp::BasicEcgPipeline<float, 250>) < 3 * sizeof(biodsp::EcgPipelineF));
  EXPECT_TRUE(3 * sizeof(biodsp::BasicEmgPipeline<float, 1000>) < sizeof(biodsp::EmgPipelineF));
  EXPECT_TRUE(sizeof(biodsp::EegPipelineF<256, 256>) < sizeof(biodsp::EegPipelineF<256>));
  return g_failures - start;
}
