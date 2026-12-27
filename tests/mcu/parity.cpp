// Runs every pipeline on an input that is bit-identical on all targets (integer
// arithmetic only) and prints the results' bit patterns. tests/validate_mcu.py
// compares the desktop and Cortex-M output. On the MCU it also reports how much
// stack configure() and process() use.
#include "biodsp/biodsp.hpp"

#include <cstdint>
#include <cstdio>
#include <cstring>

namespace {

std::uint32_t g_rng = 1;
double noise() {  // uniform in [-1/64, 1/64)
  g_rng = g_rng * 1664525u + 1013904223u;
  return static_cast<double>(static_cast<std::int32_t>(g_rng)) / 137438953472.0;
}

double tri(int phase, int centre, int half) {
  const int d = phase > centre ? phase - centre : centre - phase;
  return d >= half ? 0.0 : static_cast<double>(half - d) / half;
}

// Beats every 200 samples (75 BPM at 250 Hz) with P, QRS and T shapes.
double ecg_input(int i) {
  const int p = i % 200;
  return 0.1 * tri(p, 40, 10) + 1.0 * tri(p, 80, 5) - 0.2 * tri(p, 87, 4) + 0.25 * tri(p, 140, 20) +
         noise();
}
double emg_input(int i) { return ((i / 1000) % 2 != 0 ? 24.0 : 1.0) * noise(); }
double eeg_input(int i) { return tri(i % 26, 13, 13) + 0.3 * tri(i % 9, 4, 4) + noise(); }

#if defined(__arm__) && !defined(__linux__)
constexpr std::size_t kStackWords = 16384;  // 64 KB watched
std::uint32_t* stack_floor() {
  std::uint32_t* sp;
  __asm__ volatile("mov %0, sp" : "=r"(sp));
  return sp;
}
template <typename Fn>
__attribute__((noinline)) long stack_used(Fn&& fn) {
  std::uint32_t* const top = stack_floor();
  volatile std::uint32_t* const low = top - kStackWords;
  for (std::size_t i = 0; i < kStackWords - 16; ++i) low[i] = 0xA5A5A5A5u;
  fn();
  std::size_t i = 0;
  while (i < kStackWords && low[i] == 0xA5A5A5A5u) ++i;
  return static_cast<long>((kStackWords - i) * 4);
}
#else
template <typename Fn>
long stack_used(Fn&& fn) {
  fn();
  return -1;
}
#endif

// newlib's printf has no %a, so print the IEEE-754 bits.
void print_bits(double v) {
  std::uint64_t b;
  std::memcpy(&b, &v, sizeof(b));
  std::printf(" %08lx%08lx", static_cast<unsigned long>(b >> 32),
              static_cast<unsigned long>(b & 0xFFFFFFFFu));
}

constexpr int kN = 5000;
double g_out[kN][3];
biodsp::EcgPipeline g_ecg;
biodsp::EmgPipeline g_emg;
biodsp::EegPipeline<128> g_eeg128;
biodsp::EegPipeline<256> g_eeg256;
biodsp::EegPipeline<512> g_eeg512;
biodsp::EegPipeline<1024> g_eeg1024;

template <typename P, typename Cfg, typename Step>
void run(const char* name, P& pipe, const Cfg& cfg, Step step) {
  g_rng = 1;
  bool ok = false;
  const long c = stack_used([&] { ok = pipe.configure(cfg); });
  const long s = stack_used([&] {
    for (int i = 0; i < kN; ++i) step(i);
  });
  std::printf("SIZE %s %d %lu %ld %ld\n", name, ok ? 1 : 0, static_cast<unsigned long>(sizeof(P)), c,
              s);
  for (int i = 0; i < kN; ++i) {
    std::printf("OUT %s", name);
    for (double v : g_out[i]) print_bits(v);
    std::printf("\n");
  }
}

template <typename P>
void run_eeg(const char* name, P& pipe) {
  biodsp::EegConfig g;
  g.fs = 256.0;
  run(name, pipe, g, [&](int i) {
    const auto s = pipe.process(eeg_input(i));
    g_out[i][0] = s.bands.alpha_abs;
    g_out[i][1] = s.bands.beta_abs;
    g_out[i][2] = s.bands.delta_rel;
  });
}

}  // namespace

int main() {
  biodsp::EcgConfig e;
  e.fs = 250.0;
  int beats[64];
  int n_beats = 0;
  run("ecg", g_ecg, e, [&](int i) {
    const auto s = g_ecg.process(ecg_input(i));
    g_out[i][0] = s.filtered;
    g_out[i][1] = s.integrated;
    g_out[i][2] = s.rmssd_ms;
    if (s.r_peak && n_beats < 64) beats[n_beats++] = static_cast<int>(s.r_index);
  });
  for (int i = 0; i < n_beats; ++i) std::printf("BEAT %d\n", beats[i]);

  biodsp::EmgConfig m;
  m.fs = 1000.0;
  m.threshold = 0.05;
  run("emg", g_emg, m, [&](int i) {
    const auto s = g_emg.process(emg_input(i));
    g_out[i][0] = s.filtered;
    g_out[i][1] = s.envelope;
    g_out[i][2] = s.active ? 1.0 : 0.0;
  });

  run_eeg("eeg128", g_eeg128);
  run_eeg("eeg256", g_eeg256);
  run_eeg("eeg512", g_eeg512);
  run_eeg("eeg1024", g_eeg1024);
  std::printf("DONE\n");
  return 0;
}
