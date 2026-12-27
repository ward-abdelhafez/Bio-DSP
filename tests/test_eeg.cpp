#include "harness.hpp"

#include "biodsp/eeg.hpp"
#include "biodsp/fft.hpp"
#include "biodsp/synthetic.hpp"

#include <cmath>
#include <complex>
#include <limits>

int test_eeg() {
  const int start = g_failures;

  biodsp::Radix2Fft<8> fft;
  std::complex<double> a[8];
  for (int i = 0; i < 8; ++i) a[i] = std::complex<double>(i == 0 ? 1.0 : 0.0, 0.0);
  fft.forward_inplace(a);
  for (int k = 0; k < 8; ++k) {
    EXPECT_NEAR(a[k].real(), 1.0, 1e-12);
    EXPECT_NEAR(a[k].imag(), 0.0, 1e-12);
  }

  biodsp::EegPipeline<256> pipe;
  biodsp::EegConfig cfg;
  cfg.fs = 256.0;
  cfg.hop = 128;
  EXPECT_TRUE(pipe.configure(cfg));

  biodsp::SyntheticEeg gen;
  biodsp::SyntheticEegConfig sc;
  sc.fs = 256.0;
  sc.noise_std = 0.01;
  EXPECT_TRUE(gen.configure(sc));

  int ready_count = 0;
  biodsp::EegBandPowers last{};
  const int n = static_cast<int>(4.0 * sc.fs);
  for (int i = 0; i < n; ++i) {
    const auto s = pipe.process(gen.next());
    if (s.spectrum_ready) {
      ++ready_count;
      last = s.bands;
      const double rel = s.bands.delta_rel + s.bands.theta_rel + s.bands.alpha_rel +
                         s.bands.beta_rel + s.bands.gamma_rel;
      EXPECT_NEAR(rel, 1.0, 1e-9);
    }
  }
  EXPECT_TRUE(ready_count >= 4);
  EXPECT_TRUE(last.alpha_abs > 0.0);
  EXPECT_TRUE(last.delta_abs > 0.0);
  EXPECT_TRUE(last.alpha_rel > 0.05);

  EXPECT_TRUE(pipe.configure(cfg));
  std::uint32_t flags = 0;
  for (int i = 0; i < 200; ++i) flags = pipe.process(0.0).artifacts;
  EXPECT_TRUE((flags & biodsp::kArtifactFlatline) != 0);
  EXPECT_TRUE((pipe.process(5000.0).artifacts & biodsp::kArtifactSaturation) != 0);
  const auto nan = pipe.process(std::numeric_limits<double>::quiet_NaN());
  EXPECT_TRUE((nan.artifacts & biodsp::kArtifactNonFinite) != 0);

  biodsp::EegPipeline<128> p128;
  biodsp::EegConfig c2;
  c2.fs = 128.0;
  EXPECT_TRUE(p128.configure(c2));
  return g_failures - start;
}
