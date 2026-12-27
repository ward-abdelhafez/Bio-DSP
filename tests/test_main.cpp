#include "harness.hpp"

#include <iostream>

int main() {
  const int before = g_failures;
  test_ring_buffer();
  test_filters();
  test_artifact();
  test_ecg();
  test_ecg_robust();
  test_emg();
  test_eeg();
  test_robustness();
  test_c_api();
  test_pr_c();
  test_float();
  test_max_fs();
  test_multi_eeg();
  test_hrv();
  test_quality();
  std::cout << "checks=" << g_checks << " failures=" << g_failures << "\n";
  return (g_failures == before && g_failures == 0) ? 0 : 1;
}
