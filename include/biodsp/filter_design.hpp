#pragma once

#include "biodsp/types.hpp"

#include <cmath>
#include <complex>

namespace biodsp {
namespace detail {

inline constexpr int kMaxAnalogPoles = 16;
inline constexpr double kPi = 3.14159265358979323846;

using Cplx = std::complex<double>;

inline bool nearly_real(const Cplx& z) noexcept { return std::abs(z.imag()) < 1e-10; }

inline void analog_butterworth_poles(int order, Cplx* poles) noexcept {
  for (int k = 0; k < order; ++k) {
    const double theta = kPi * static_cast<double>(2 * k + order + 1) / static_cast<double>(2 * order);
    poles[k] = std::exp(Cplx(0.0, theta));
  }
}

inline int lp_to_bp(const Cplx* lp_poles, int n, double omega0, double bw, Cplx* bp_zeros,
                    Cplx* bp_poles) noexcept {
  const double half_bw = 0.5 * bw;
  int pcount = 0;
  for (int i = 0; i < n; ++i) {
    const Cplx term = half_bw * lp_poles[i];
    const Cplx disc = std::sqrt(term * term - Cplx(omega0 * omega0, 0.0));
    bp_poles[pcount++] = term + disc;
    bp_poles[pcount++] = term - disc;
  }
  // Butterworth LP zeros at infinity become n zeros at s=0 and n at infinity.
  for (int i = 0; i < n; ++i) {
    bp_zeros[i] = Cplx(0.0, 0.0);
  }
  return pcount;
}

inline void bilinear(const Cplx* z_in, int z_count, const Cplx* p_in, int p_count, double fs,
                     Cplx* z_out, Cplx* p_out, double& gain_out, double analog_gain) noexcept {
  const double k = 2.0 * fs;
  Cplx num(analog_gain, 0.0);
  Cplx den(1.0, 0.0);
  for (int i = 0; i < z_count; ++i) {
    z_out[i] = (k + z_in[i]) / (k - z_in[i]);
    num *= (k - z_in[i]);
  }
  for (int i = 0; i < p_count; ++i) {
    p_out[i] = (k + p_in[i]) / (k - p_in[i]);
    den *= (k - p_in[i]);
  }
  const int extra = p_count - z_count;
  for (int i = 0; i < extra; ++i) {
    z_out[z_count + i] = Cplx(-1.0, 0.0);
  }
  const Cplx g = num / den;
  gain_out = g.real();
}

inline int find_conjugate(const Cplx* arr, bool* used, int n, int i) noexcept {
  int best = -1;
  double best_d = 1e300;
  for (int j = 0; j < n; ++j) {
    if (used[j] || j == i) {
      continue;
    }
    const double d = std::abs(arr[j] - std::conj(arr[i]));
    if (d < best_d) {
      best_d = d;
      best = j;
    }
  }
  return best;
}

inline int take_closest_zero(Cplx* zeros, bool* used, int n, const Cplx& target) noexcept {
  int best = -1;
  double best_d = 1e300;
  for (int j = 0; j < n; ++j) {
    if (used[j]) {
      continue;
    }
    const double d = std::abs(zeros[j] - target);
    if (d < best_d) {
      best_d = d;
      best = j;
    }
  }
  return best;
}

inline void roots_to_ba(const Cplx& r0, const Cplx& r1, double& c0, double& c1, double& c2) noexcept {
  // (1 - r0 z^-1)(1 - r1 z^-1) = 1 - (r0+r1) z^-1 + r0 r1 z^-2
  const Cplx s = r0 + r1;
  const Cplx p = r0 * r1;
  c0 = 1.0;
  c1 = -s.real();
  c2 = p.real();
}

inline bool zpk_to_sos(Cplx* zeros, int z_count, Cplx* poles, int p_count, double gain,
                       SosCascade& out) noexcept {
  if (p_count < 1 || p_count > kMaxAnalogPoles || (p_count % 2) != 0) {
    return false;
  }
  const int sections = p_count / 2;
  if (sections > kMaxSosSections) {
    return false;
  }

  bool pole_used[kMaxAnalogPoles]{};
  bool zero_used[kMaxAnalogPoles]{};
  out.count = sections;

  for (int s = 0; s < sections; ++s) {
    int pi = -1;
    double best_r = -1.0;
    for (int i = 0; i < p_count; ++i) {
      if (pole_used[i]) {
        continue;
      }
      const double r = std::abs(poles[i]);
      if (r > best_r) {
        best_r = r;
        pi = i;
      }
    }
    if (pi < 0) {
      return false;
    }
    pole_used[pi] = true;
    Cplx p0 = poles[pi];
    Cplx p1 = p0;
    if (!nearly_real(p0)) {
      const int pj = find_conjugate(poles, pole_used, p_count, pi);
      if (pj < 0) {
        return false;
      }
      pole_used[pj] = true;
      p1 = poles[pj];
    } else {
      int pj = -1;
      double best = 1e300;
      for (int i = 0; i < p_count; ++i) {
        if (pole_used[i]) {
          continue;
        }
        const double d = std::abs(poles[i].imag());
        if (d < best) {
          best = d;
          pj = i;
        }
      }
      if (pj >= 0) {
        pole_used[pj] = true;
        p1 = poles[pj];
      } else {
        p1 = Cplx(0.0, 0.0);
      }
    }

    const int z0i = take_closest_zero(zeros, zero_used, z_count, p0);
    if (z0i < 0) {
      return false;
    }
    zero_used[z0i] = true;
    Cplx z0 = zeros[z0i];
    Cplx z1 = z0;
    if (!nearly_real(z0)) {
      const int z1i = find_conjugate(zeros, zero_used, z_count, z0i);
      if (z1i < 0) {
        return false;
      }
      zero_used[z1i] = true;
      z1 = zeros[z1i];
    } else {
      const int z1i = take_closest_zero(zeros, zero_used, z_count, p1);
      if (z1i < 0) {
        return false;
      }
      zero_used[z1i] = true;
      z1 = zeros[z1i];
    }

    double b0 = 1.0, b1 = 0.0, b2 = 0.0;
    double a0 = 1.0, a1 = 0.0, a2 = 0.0;
    roots_to_ba(z0, z1, b0, b1, b2);
    roots_to_ba(p0, p1, a0, a1, a2);
    out.sections[s] = BiquadCoeffs{b0, b1, b2, a1, a2};
  }

  out.sections[0].b0 *= gain;
  out.sections[0].b1 *= gain;
  out.sections[0].b2 *= gain;

  // Pair sections with lowest pole radius first for slightly better cascade scaling.
  for (int i = 0; i < sections; ++i) {
    for (int j = i + 1; j < sections; ++j) {
      const double ri = std::abs(out.sections[i].a2);
      const double rj = std::abs(out.sections[j].a2);
      if (rj < ri) {
        const BiquadCoeffs tmp = out.sections[i];
        out.sections[i] = out.sections[j];
        out.sections[j] = tmp;
      }
    }
  }
  // Keep overall gain on the first section after reordering.
  // Gain was applied to the original section 0; after swap it may have moved.
  // Re-apply by measuring product of b0? Safer: apply gain after reorder by
  // finding which section currently holds the original gained coefficients.
  // We applied gain before sorting, so it moved with its section. That is fine.

  return true;
}

}  // namespace detail

inline bool design_butterworth_bandpass(double fs, double low_hz, double high_hz, int order,
                                        SosCascade& out) noexcept {
  out = SosCascade{};
  if (!is_usable_config(fs) || !is_usable_config(low_hz) || !is_usable_config(high_hz) ||
      !(fs > 0.0) || !(low_hz > 0.0) || !(high_hz > low_hz) || !(high_hz < 0.5 * fs) || order < 1 ||
      order > kMaxSosSections) {
    return false;
  }

  detail::Cplx lp_poles[detail::kMaxAnalogPoles]{};
  detail::analog_butterworth_poles(order, lp_poles);

  const double omega1 = 2.0 * fs * std::tan(detail::kPi * low_hz / fs);
  const double omega2 = 2.0 * fs * std::tan(detail::kPi * high_hz / fs);
  const double bw = omega2 - omega1;
  const double omega0 = std::sqrt(omega1 * omega2);

  detail::Cplx bp_zeros[detail::kMaxAnalogPoles]{};
  detail::Cplx bp_poles[detail::kMaxAnalogPoles]{};
  const int p_count = detail::lp_to_bp(lp_poles, order, omega0, bw, bp_zeros, bp_poles);
  const int z_count = order;  // finite analog zeros at s=0
  const double analog_gain = std::pow(bw, order);

  detail::Cplx z_d[detail::kMaxAnalogPoles]{};
  detail::Cplx p_d[detail::kMaxAnalogPoles]{};
  double gain = 1.0;
  detail::bilinear(bp_zeros, z_count, bp_poles, p_count, fs, z_d, p_d, gain, analog_gain);

  return detail::zpk_to_sos(z_d, p_count, p_d, p_count, gain, out);
}

inline bool design_notch(double fs, double f0_hz, double q, BiquadCoeffs& out) noexcept {
  out = BiquadCoeffs{};
  if (!is_usable_config(fs) || !is_usable_config(f0_hz) || !is_usable_config(q) || !(fs > 0.0) ||
      !(f0_hz > 0.0) || !(f0_hz < 0.5 * fs) || !(q > 0.0)) {
    return false;
  }
  double w0 = 2.0 * f0_hz / fs;
  const double bw = w0 / q;
  w0 *= detail::kPi;
  const double bw_rad = bw * detail::kPi;
  const double beta = std::tan(bw_rad / 2.0);
  const double gain = 1.0 / (1.0 + beta);
  out.b0 = gain;
  out.b1 = gain * (-2.0 * std::cos(w0));
  out.b2 = gain;
  out.a1 = -2.0 * gain * std::cos(w0);
  out.a2 = 2.0 * gain - 1.0;
  return true;
}

}  // namespace biodsp
