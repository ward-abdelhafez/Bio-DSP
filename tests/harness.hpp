#pragma once

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <string>

inline int g_checks = 0;
inline int g_failures = 0;

inline void expect_true(bool cond, const char* expr, const char* file, int line) {
  ++g_checks;
  if (!cond) {
    ++g_failures;
    std::cerr << file << ":" << line << " EXPECT_TRUE failed: " << expr << "\n";
  }
}

inline void expect_near(double a, double b, double eps, const char* expr, const char* file,
                        int line) {
  ++g_checks;
  if (!(std::isfinite(a) && std::isfinite(b) && std::abs(a - b) <= eps)) {
    ++g_failures;
    std::cerr << file << ":" << line << " EXPECT_NEAR failed: " << expr << " (" << a << " vs " << b
              << ", eps=" << eps << ")\n";
  }
}

#define EXPECT_TRUE(cond) expect_true((cond), #cond, __FILE__, __LINE__)
#define EXPECT_NEAR(a, b, eps) expect_near((a), (b), (eps), #a " ~= " #b, __FILE__, __LINE__)
#define EXPECT_EQ(a, b) expect_true((a) == (b), #a " == " #b, __FILE__, __LINE__)

int test_ring_buffer();
int test_filters();
int test_artifact();
int test_ecg();
int test_ecg_robust();
int test_emg();
int test_eeg();
int test_robustness();
int test_c_api();
int test_pr_c();
int test_float();
int test_max_fs();
int test_multi_eeg();
int test_hrv();
int test_quality();
