#include "biodsp/biodsp.hpp"
#include "biodsp/biodsp_c.h"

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

void* operator new(std::size_t n, const std::nothrow_t&) noexcept {
  try {
    return operator new(n);
  } catch (...) {
    return nullptr;
  }
}

void operator delete(void* p) noexcept { std::free(p); }
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }
void operator delete(void* p, const std::nothrow_t&) noexcept { std::free(p); }

int main() {
  biodsp::ButterworthBandpass bp;
  biodsp::NotchFilter notch;
  biodsp::EcgPipeline ecg;
  biodsp::EmgPipeline emg;
  biodsp::EegPipeline<256> eeg;
  biodsp::EcgPipelineF ecg_f;
  biodsp::EmgPipelineF emg_f;
  biodsp::EegPipelineF<256> eeg_f;
  biodsp::MultiEegPipeline<3, 128> multi;
  biodsp::MultiEegPipelineF<3, 128> multi_f;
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
  biodsp::MultiEegConfig xc;
  xc.fs = 256.0;
  biodsp::SyntheticEcgConfig sec;
  sec.fs = 250.0;
  biodsp::SyntheticEmgConfig smc;
  smc.fs = 1000.0;
  biodsp::SyntheticEegConfig sgc;
  sgc.fs = 256.0;
  if (!ecg_f.configure(ec) || !emg_f.configure(mc) || !eeg_f.configure(gc) || !ecg.configure(ec) || !emg.configure(mc) || !eeg.configure(gc) || !ecg_gen.configure(sec) ||
      !multi.configure(xc) || !multi_f.configure(xc) ||
      !emg_gen.configure(smc) || !eeg_gen.configure(sgc)) {
    std::cerr << "pipeline configure failed\n";
    return 1;
  }

  biodsp_bandpass* c_bp = nullptr;
  biodsp_notch* c_nt = nullptr;
  biodsp_artifact* c_ar = nullptr;
  biodsp_ecg* c_ecg = nullptr;
  biodsp_emg* c_emg = nullptr;
  biodsp_eeg* c_eeg = nullptr;
  if (biodsp_bandpass_create(&c_bp, 250.0, 5.0, 15.0, 4) != BIODSP_OK ||
      biodsp_notch_create(&c_nt, 250.0, 50.0, 30.0) != BIODSP_OK ||
      biodsp_artifact_create(&c_ar, 64, 5.0, 1e-6) != BIODSP_OK ||
      biodsp_ecg_create(&c_ecg, 250.0, 1, 50.0) != BIODSP_OK ||
      biodsp_emg_create(&c_emg, 1000.0, 0.05, 1, 50.0) != BIODSP_OK ||
      biodsp_eeg_create(&c_eeg, 256.0, 256, 128) != BIODSP_OK) {
    std::cerr << "C API create failed\n";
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
    (void)biodsp_bandpass_process(c_bp, 0.01 * i);
    (void)biodsp_notch_process(c_nt, 0.01 * i);
    (void)biodsp_artifact_process(c_ar, 0.01 * i);
    biodsp_ecg_sample ces{};
    biodsp_emg_sample cms{};
    biodsp_eeg_sample cgs{};
    (void)biodsp_ecg_process(c_ecg, 0.01 * i, &ces);
    (void)biodsp_emg_process(c_emg, 0.01 * i, &cms);
    (void)biodsp_eeg_process(c_eeg, 0.01 * i, &cgs);
  }

  g_allocs.store(0);
  g_count.store(true);
  static BIODSP_STORAGE(static_mem, BIODSP_EMG_STORAGE_SIZE);
  biodsp_emg* c_static = nullptr;
  biodsp_emg_config c_static_cfg;
  if (biodsp_emg_config_init(&c_static_cfg, sizeof c_static_cfg) != BIODSP_OK ||
      biodsp_emg_create_in(&c_static, &static_mem, sizeof static_mem, &c_static_cfg) != BIODSP_OK) {
    std::cerr << "C API create_in failed\n";
    return 1;
  }
  biodsp_emg_destroy(c_static);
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
    (void)ecg_f.process(static_cast<float>(xe));
    (void)emg_f.process(static_cast<float>(xm));
    (void)eeg_f.process(static_cast<float>(xg));
    const double frame[3] = {xg, xe, 0.0};
    const float frame_f[3] = {static_cast<float>(xg), static_cast<float>(xe), 0.0f};
    (void)multi.process(frame);
    (void)multi_f.process(frame_f);
    volatile double cy1 = biodsp_bandpass_process(c_bp, xe);
    volatile double cy2 = biodsp_notch_process(c_nt, xe);
    volatile auto cflags = biodsp_artifact_process(c_ar, xe);
    biodsp_ecg_sample ces{};
    biodsp_emg_sample cms{};
    biodsp_eeg_sample cgs{};
    (void)biodsp_ecg_process(c_ecg, xe, &ces);
    (void)biodsp_emg_process(c_emg, xm, &cms);
    (void)biodsp_eeg_process(c_eeg, xg, &cgs);
    (void)y1;
    (void)y2;
    (void)es;
    (void)ms;
    (void)gs;
    (void)flags;
    (void)cy1;
    (void)cy2;
    (void)cflags;
  }
  g_count.store(false);

  biodsp_bandpass_destroy(c_bp);
  biodsp_notch_destroy(c_nt);
  biodsp_artifact_destroy(c_ar);
  biodsp_ecg_destroy(c_ecg);
  biodsp_emg_destroy(c_emg);
  biodsp_eeg_destroy(c_eeg);

  const std::size_t n = g_allocs.load();
  std::cout << "streaming allocations=" << n << "\n";
  return n == 0 ? 0 : 1;
}
