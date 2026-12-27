#include "biodsp/biodsp.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

using Clock = std::chrono::steady_clock;

struct Stats {
  double p50_ns = 0.0;
  double p99_ns = 0.0;
  double samples_per_sec = 0.0;
  double mean_ns = 0.0;
  double max_ns = 0.0;
  double busy_p50_ns = 0.0;  // median over the samples that do the extra work
  std::size_t busy_count = 0;
};

double median(std::vector<double>& v) {
  if (v.empty()) return 0.0;
  std::sort(v.begin(), v.end());
  return v[v.size() / 2];
}

Stats summarize(std::vector<double>& ns, std::vector<double>& busy, double total_s, std::size_t n) {
  std::sort(ns.begin(), ns.end());
  Stats s;
  s.p50_ns = ns[ns.size() / 2];
  s.p99_ns = ns[static_cast<std::size_t>(0.99 * static_cast<double>(ns.size() - 1))];
  double sum = 0.0;
  for (double v : ns) sum += v;
  s.mean_ns = sum / static_cast<double>(ns.size());
  s.samples_per_sec = static_cast<double>(n) / total_s;
  s.max_ns = ns.back();
  s.busy_count = busy.size();
  s.busy_p50_ns = median(busy);
  return s;
}

// fn returns true for samples that do extra work (an R peak, an FFT hop). They
// are too rare to show up in p50 or, for the EEG, even in p99.
template <typename Fn>
Stats bench_loop(std::size_t n, Fn&& fn) {
  std::vector<double> lat;
  lat.resize(n);
  std::vector<double> busy;
  busy.reserve(n);
  const auto t0 = Clock::now();
  for (std::size_t i = 0; i < n; ++i) {
    const auto a = Clock::now();
    const bool is_busy = fn(i);
    const auto b = Clock::now();
    lat[i] = std::chrono::duration<double, std::nano>(b - a).count();
    if (is_busy) busy.push_back(lat[i]);
  }
  const auto t1 = Clock::now();
  const double total_s = std::chrono::duration<double>(t1 - t0).count();
  return summarize(lat, busy, total_s, n);
}

void print_stats(const char* name, const Stats& s) {
  std::cout << name << "  p50=" << s.p50_ns << " ns/sample  p99=" << s.p99_ns
            << " ns/sample  max=" << s.max_ns << " ns  mean=" << s.mean_ns
            << " ns/sample  throughput=" << s.samples_per_sec << " samples/s";
  if (s.busy_count > 0) {
    std::cout << "  busy p50=" << s.busy_p50_ns << " ns (" << s.busy_count << " samples)";
  }
  std::cout << "\n";
}

void write_stats(std::ostream& out, const char* name, const Stats& s, const char* end) {
  out << "  \"" << name << "\": {\"p50_ns\": " << s.p50_ns << ", \"p99_ns\": " << s.p99_ns
      << ", \"max_ns\": " << s.max_ns << ", \"busy_p50_ns\": " << s.busy_p50_ns
      << ", \"mean_ns\": " << s.mean_ns << ", \"samples_per_sec\": " << s.samples_per_sec << "}"
      << end;
}

void write_json(const std::string& path, double timer_ns, const Stats& ecg, const Stats& emg,
                const Stats& eeg) {
  std::ofstream out(path);
  out << "{\n  \"timer_ns\": " << timer_ns << ",\n";
  write_stats(out, "ecg", ecg, ",\n");
  write_stats(out, "emg", emg, ",\n");
  write_stats(out, "eeg", eeg, "\n");
  out << "}\n";
}

}  // namespace

int main(int argc, char** argv) {
  std::string json_path;
  for (int i = 1; i < argc; ++i) {
    if (std::string(argv[i]) == "--json" && i + 1 < argc) {
      json_path = argv[++i];
    }
  }

  constexpr std::size_t kN = 20000;

  biodsp::SyntheticEcg ecg_gen;
  biodsp::SyntheticEcgConfig ecfg;
  ecfg.fs = 250.0;
  ecg_gen.configure(ecfg);
  std::vector<double> ecg_x(kN);
  for (double& v : ecg_x) v = ecg_gen.next();

  biodsp::SyntheticEmg emg_gen;
  biodsp::SyntheticEmgConfig mcfg;
  mcfg.fs = 1000.0;
  emg_gen.configure(mcfg);
  std::vector<double> emg_x(kN);
  for (double& v : emg_x) v = emg_gen.next();

  biodsp::SyntheticEeg eeg_gen;
  biodsp::SyntheticEegConfig gcfg;
  gcfg.fs = 256.0;
  eeg_gen.configure(gcfg);
  std::vector<double> eeg_x(kN);
  for (double& v : eeg_x) v = eeg_gen.next();

  biodsp::EcgPipeline ecg;
  biodsp::EcgConfig e;
  e.fs = 250.0;
  ecg.configure(e);
  biodsp::EmgPipeline emg;
  biodsp::EmgConfig m;
  m.fs = 1000.0;
  emg.configure(m);
  biodsp::EegPipeline<256> eeg;
  biodsp::EegConfig g;
  g.fs = 256.0;
  eeg.configure(g);

  // Warm caches / branch predictors.
  for (std::size_t i = 0; i < 512; ++i) {
    (void)ecg.process(ecg_x[i]);
    (void)emg.process(emg_x[i]);
    (void)eeg.process(eeg_x[i]);
  }
  ecg.reset();
  emg.reset();
  eeg.reset();

  // Cost of reading the clock, which every per-sample figure includes.
  const Stats timer = bench_loop(kN, [](std::size_t) { return false; });
  const Stats ecg_s = bench_loop(kN, [&](std::size_t i) { return ecg.process(ecg_x[i]).r_peak; });
  const Stats emg_s = bench_loop(kN, [&](std::size_t i) {
    (void)emg.process(emg_x[i]);
    return false;
  });
  const Stats eeg_s = bench_loop(kN, [&](std::size_t i) { return eeg.process(eeg_x[i]).spectrum_ready; });

  std::cout << "Bio-DSP C++ streaming benchmark (" << kN << " samples)\n";
  std::cout << "Clock overhead included in every figure: " << timer.p50_ns << " ns\n";
  print_stats("ECG", ecg_s);
  print_stats("EMG", emg_s);
  print_stats("EEG", eeg_s);

  if (!json_path.empty()) {
    write_json(json_path, timer.p50_ns, ecg_s, emg_s, eeg_s);
  }
  return 0;
}
