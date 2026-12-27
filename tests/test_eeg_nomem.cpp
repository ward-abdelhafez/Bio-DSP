#include "biodsp/biodsp_c.h"

#include <cstdlib>
#include <iostream>
#include <new>

static int g_new_calls = 0;
static int g_fail_after = 1000000;

void* operator new(std::size_t n) {
  ++g_new_calls;
  if (g_new_calls > g_fail_after) {
    throw std::bad_alloc();
  }
  void* p = std::malloc(n == 0 ? 1 : n);
  if (p == nullptr) {
    throw std::bad_alloc();
  }
  return p;
}

void* operator new(std::size_t n, const std::nothrow_t&) noexcept {
  ++g_new_calls;
  if (g_new_calls > g_fail_after) {
    return nullptr;
  }
  return std::malloc(n == 0 ? 1 : n);
}

void operator delete(void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete(void* p, const std::nothrow_t&) noexcept { std::free(p); }

int main() {
  // First nothrow new allocates the handle; the second allocates the pipeline.
  g_fail_after = 1;
  g_new_calls = 0;
  biodsp_eeg* eeg = nullptr;
  const biodsp_status st = biodsp_eeg_create(&eeg, 256.0, 128, 64);
  if (st != BIODSP_ERR_NOMEM || eeg != nullptr) {
    std::cerr << "expected NOMEM, got " << st << "\n";
    return 1;
  }
  return 0;
}
