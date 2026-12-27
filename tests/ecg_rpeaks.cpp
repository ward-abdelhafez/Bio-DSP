// Validation helper: raw float64 samples on stdin, one accepted r_index per line on
// stdout. Arguments: fs, notch Hz, and "float" for the single-precision pipeline.
// The CLI writes a full CSV row per sample, too slow for 30-minute records.
#include "biodsp/ecg.hpp"

#include <cstdio>
#include <cstdlib>
#include <cstring>

template <typename T>
static int run(const biodsp::EcgConfig& cfg) {
  static biodsp::BasicEcgPipeline<T> pipe;
  if (!pipe.configure(cfg)) {
    std::fputs("invalid ECG configuration\n", stderr);
    return 1;
  }
  double x = 0.0;
  while (std::fread(&x, sizeof x, 1, stdin) == 1) {
    const auto s = pipe.process(static_cast<T>(x));
    if (s.r_peak) std::printf("%lld\n", static_cast<long long>(s.r_index));
  }
  return 0;
}

int main(int argc, char** argv) {
  biodsp::EcgConfig cfg;
  if (argc > 1) cfg.fs = std::atof(argv[1]);
  if (argc > 2) cfg.notch_hz = std::atof(argv[2]);
  const bool single = argc > 3 && std::strcmp(argv[3], "float") == 0;
  return single ? run<float>(cfg) : run<double>(cfg);
}
