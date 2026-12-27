// Built with -ffast-math, under which std::isfinite may be folded to true. Checks
// inspect the bits, for the same reason.
#include "biodsp/biodsp.hpp"

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>

namespace {

bool finite_bits(double x) {
  std::uint64_t b = 0;
  std::memcpy(&b, &x, sizeof b);
  return ((b >> 52) & 0x7ff) != 0x7ff;
}

}  // namespace

int main() {
  int failures = 0;
  // Parsed at run time so the compiler cannot see the values.
  for (const char* text : {"nan", "inf", "-inf", "1e300"}) {
    const double bad = std::strtod(text, nullptr);
    biodsp::ButterworthBandpass bp;
    biodsp::EcgPipeline ecg;
    biodsp::EmgPipeline emg;
    biodsp::EegPipeline<128> eeg;
    biodsp::EcgPipelineF ecg_f;
    biodsp::EegPipelineF<128> eeg_f;
    if (!bp.configure(250.0, 5.0, 15.0) || !ecg.configure({}) || !emg.configure({}) ||
        !eeg.configure({}) || !ecg_f.configure({}) || !eeg_f.configure({})) {
      return 1;
    }
    biodsp::Lcg rng(2);
    bool flagged = false;
    bool finite = true;
    for (int i = 0; i < 1000; ++i) {
      const double x = i == 100 ? bad : rng.normal();
      const auto a = ecg.process(x);
      const auto b = emg.process(x);
      const auto c = eeg.process(x);
      const auto d = ecg_f.process(static_cast<float>(x));
      const auto e = eeg_f.process(static_cast<float>(x));
      if (i == 100) {
        flagged = (a.artifacts & b.artifacts & c.artifacts & d.artifacts & e.artifacts & biodsp::kArtifactNonFinite) != 0;
      }
      finite = finite && finite_bits(bp.process(x)) && finite_bits(a.integrated) &&
               finite_bits(b.envelope) && finite_bits(c.bands.alpha_abs) &&
               finite_bits(static_cast<double>(d.integrated)) &&
               finite_bits(static_cast<double>(e.bands.alpha_abs));
    }
    if (!flagged || !finite) {
      std::printf("%s: flagged=%d finite=%d\n", text, flagged, finite);
      ++failures;
    }
  }
  return failures == 0 ? 0 : 1;
}
