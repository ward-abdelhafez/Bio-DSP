#pragma once

#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <type_traits>

namespace biodsp {

template <std::size_t N, typename T = double>
class Radix2Fft {
  static_assert(N >= 2 && (N & (N - 1)) == 0, "FFT size must be a power of two");

 public:
  using Complex = std::complex<T>;

  Radix2Fft() noexcept { init_tables(); }

  void init_tables() noexcept {
    std::size_t bits = 0;
    for (std::size_t t = N; t > 1; t >>= 1) {
      ++bits;
    }
    for (std::size_t i = 0; i < N; ++i) {
      std::size_t x = i;
      std::size_t y = 0;
      for (std::size_t b = 0; b < bits; ++b) {
        y = (y << 1) | (x & 1u);
        x >>= 1;
      }
      bitrev_[i] = static_cast<Index>(y);
    }
    constexpr double kPi = 3.14159265358979323846;
    for (std::size_t i = 0; i < N / 2; ++i) {
      const double ang = -2.0 * kPi * static_cast<double>(i) / static_cast<double>(N);
      twiddle_[i] = Complex(static_cast<T>(std::cos(ang)), static_cast<T>(std::sin(ang)));
    }
    for (std::size_t i = 0; i < N; ++i) {
      hann_[i] = static_cast<T>(0.5 * (1.0 - std::cos(2.0 * kPi * static_cast<double>(i) /
                                                     static_cast<double>(N - 1))));
    }
  }

  void apply_hann(T* x) const noexcept {
    for (std::size_t i = 0; i < N; ++i) {
      x[i] *= hann_[i];
    }
  }

  void forward_inplace(Complex* a) const noexcept {
    for (std::size_t i = 0; i < N; ++i) {
      const std::size_t j = bitrev_[i];
      if (j > i) {
        const Complex tmp = a[i];
        a[i] = a[j];
        a[j] = tmp;
      }
    }
    for (std::size_t len = 2; len <= N; len <<= 1) {
      const std::size_t half = len >> 1;
      const std::size_t step = N / len;
      for (std::size_t i = 0; i < N; i += len) {
        for (std::size_t j = 0; j < half; ++j) {
          const Complex u = a[i + j];
          // Written out: operator* on std::complex also checks for NaN on every call.
          const Complex x = a[i + j + half];
          const Complex w = twiddle_[j * step];
          const Complex v(x.real() * w.real() - x.imag() * w.imag(),
                          x.real() * w.imag() + x.imag() * w.real());
          a[i + j] = u + v;
          a[i + j + half] = u - v;
        }
      }
    }
  }

  void forward_real(const T* x, Complex* out) const noexcept {
    for (std::size_t i = 0; i < N; ++i) {
      out[i] = Complex(x[i], T(0));
    }
    forward_inplace(out);
  }

  [[nodiscard]] const std::array<T, N>& hann() const noexcept { return hann_; }

 private:
  using Index = std::conditional_t<(N <= 65536), std::uint16_t, std::uint32_t>;
  std::array<Index, N> bitrev_{};
  std::array<Complex, N / 2> twiddle_{};
  std::array<T, N> hann_{};
};

}  // namespace biodsp
