#include "biodsp/biodsp.hpp"

#include <atomic>
#include <cstdlib>
#include <iostream>
#include <new>

namespace {
std::atomic<std::size_t> g_allocs{0};
std::atomic<bool> g_count{false};
}  // namespace

void* operator new(std::size_t n) {
  if (g_count.load(std::memory_order_relaxed)) {
    g_allocs.fetch_add(1, std::memory_order_relaxed);
  }
  if (n == 0) {
    n = 1;
  }
  void* p = std::malloc(n);
  if (p == nullptr) {
    throw std::bad_alloc();
  }
  return p;
}

void* operator new[](std::size_t n) { return operator new(n); }

void operator delete(void* p) noexcept { std::free(p); }
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }

int main() {
  biodsp::ButterworthBandpass bp;
  biodsp::NotchFilter notch;
  biodsp::EcgPipeline ecg;
  biodsp::EmgPipeline emg;
  biodsp::EegPipeline<256> eeg;
  biodsp::ArtifactDetector<64> art;
  biodsp::SyntheticEcg ecg_gen;
  biodsp::SyntheticEmg emg_gen;
  biodsp::SyntheticEeg eeg_gen;

  if (!bp.configure(250.0, 5.0, 15.0, 4) || !notch.configure(250.0, 50.0, 30.0)) {
    std::cerr << "filter configure failed\n";
    return 1;
  }
  biodsp::EcgConfig ec;
  ec.fs = 250.0;
  biodsp::EmgConfig mc;
  mc.fs = 1000.0;
  biodsp::EegConfig gc;
  gc.fs = 256.0;
  biodsp::SyntheticEcgConfig sec;
  sec.fs = 250.0;
  biodsp::SyntheticEmgConfig smc;
  smc.fs = 1000.0;
  biodsp::SyntheticEegConfig sgc;
  sgc.fs = 256.0;
  if (!ecg.configure(ec) || !emg.configure(mc) || !eeg.configure(gc) || !ecg_gen.configure(sec) ||
      !emg_gen.configure(smc) || !eeg_gen.configure(sgc)) {
    std::cerr << "pipeline configure failed\n";
    return 1;
  }

  // Warm-up outside the counted region.
  for (int i = 0; i < 64; ++i) {
    (void)bp.process(0.01 * i);
    (void)notch.process(0.01 * i);
    (void)ecg.process(ecg_gen.next());
    (void)emg.process(emg_gen.next());
    (void)eeg.process(eeg_gen.next());
    (void)art.update(0.01 * i);
  }

  g_allocs.store(0);
  g_count.store(true);
  for (int i = 0; i < 4000; ++i) {
    // Include the artifact, lead-off/relearn and searchback paths of the detector.
    const double clean = ecg_gen.next();
    const double xe = (i >= 1500 && i < 2500) ? 0.0
                      : (i % 997 == 0)        ? 40.0
                      : (i / 200 % 7 == 3)    ? 0.35 * clean
                                              : clean;
    const double xm = emg_gen.next();
    const double xg = eeg_gen.next();
    volatile double y1 = bp.process(xe);
    volatile double y2 = notch.process(xe);
    const auto es = ecg.process(xe);
    const auto ms = emg.process(xm);
    const auto gs = eeg.process(xg);
    volatile auto flags = art.update(xe);
    (void)y1;
    (void)y2;
    (void)es;
    (void)ms;
    (void)gs;
    (void)flags;
  }
  g_count.store(false);

  const std::size_t n = g_allocs.load();
  std::cout << "streaming allocations=" << n << "\n";
  return n == 0 ? 0 : 1;
}
