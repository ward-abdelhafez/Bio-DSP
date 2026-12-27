#include "biodsp/biodsp.hpp"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

namespace {

struct Options {
  std::string command;
  double fs = 0.0;
  double low = 0.0;
  double high = 0.0;
  double freq = 50.0;
  double q = 30.0;
  int order = 4;
  std::string input;
  std::string output;
  bool synthetic = false;
  double duration = 8.0;
  int window = 256;
  int hop = 0;
  double threshold = 0.05;
  int notch = 1;
  double notch_hz = 50.0;
  int column = -1;  // -1: last field when a comma is present, else the only field
};

void usage() {
  std::cerr
      << "Bio-DSP CLI " << biodsp::version() << "\n"
      << "Usage:\n"
      << "  biodsp_cli filter --fs HZ --low HZ --high HZ [--order N] (--input CSV | --synthetic) \n"
      << "  biodsp_cli notch  --fs HZ --freq HZ [--q Q] (--input CSV | --synthetic)\n"
      << "  biodsp_cli ecg    --fs HZ [--notch 0|1] [--notch-hz HZ] (--input CSV | --synthetic)\n"
      << "  biodsp_cli emg    --fs HZ [--threshold T] (--input CSV | --synthetic)\n"
      << "  biodsp_cli eeg    --fs HZ [--window 128|256|512|1024] [--hop N] (--input CSV | --synthetic)\n"
      << "Common: --duration SEC  --output PATH  --column N\n"
      << "CSV: one sample per line, or comma-separated rows. Default value column is the last field.\n";
}

bool parse_double(const char* s, double& out) {
  char* end = nullptr;
  out = std::strtod(s, &end);
  return end != s;
}

bool parse_args(int argc, char** argv, Options& opt) {
  if (argc < 2) {
    return false;
  }
  opt.command = argv[1];
  for (int i = 2; i < argc; ++i) {
    const std::string a = argv[i];
    auto need = [&](const char* name) -> const char* {
      if (i + 1 >= argc) {
        std::cerr << "missing value for " << name << "\n";
        return nullptr;
      }
      return argv[++i];
    };
    if (a == "--fs") {
      const char* v = need("--fs");
      if (!v || !parse_double(v, opt.fs)) return false;
    } else if (a == "--low") {
      const char* v = need("--low");
      if (!v || !parse_double(v, opt.low)) return false;
    } else if (a == "--high") {
      const char* v = need("--high");
      if (!v || !parse_double(v, opt.high)) return false;
    } else if (a == "--freq") {
      const char* v = need("--freq");
      if (!v || !parse_double(v, opt.freq)) return false;
    } else if (a == "--q") {
      const char* v = need("--q");
      if (!v || !parse_double(v, opt.q)) return false;
    } else if (a == "--order") {
      const char* v = need("--order");
      if (!v) return false;
      opt.order = std::atoi(v);
    } else if (a == "--input") {
      const char* v = need("--input");
      if (!v) return false;
      opt.input = v;
    } else if (a == "--output") {
      const char* v = need("--output");
      if (!v) return false;
      opt.output = v;
    } else if (a == "--synthetic") {
      opt.synthetic = true;
    } else if (a == "--duration") {
      const char* v = need("--duration");
      if (!v || !parse_double(v, opt.duration)) return false;
    } else if (a == "--window") {
      const char* v = need("--window");
      if (!v) return false;
      opt.window = std::atoi(v);
    } else if (a == "--hop") {
      const char* v = need("--hop");
      if (!v) return false;
      opt.hop = std::atoi(v);
    } else if (a == "--threshold") {
      const char* v = need("--threshold");
      if (!v || !parse_double(v, opt.threshold)) return false;
    } else if (a == "--notch") {
      const char* v = need("--notch");
      if (!v) return false;
      opt.notch = std::atoi(v);
    } else if (a == "--notch-hz") {
      const char* v = need("--notch-hz");
      if (!v || !parse_double(v, opt.notch_hz)) return false;
    } else if (a == "--column") {
      const char* v = need("--column");
      if (!v) return false;
      opt.column = std::atoi(v);
      if (opt.column < 0) return false;
    } else if (a == "--help" || a == "-h") {
      return false;
    } else {
      std::cerr << "unknown option " << a << "\n";
      return false;
    }
  }
  return true;
}

bool parse_field(const std::string& line, int column, double& out) {
  int idx = 0;
  std::size_t start = 0;
  while (start <= line.size()) {
    const std::size_t comma = line.find(',', start);
    if (idx == column) {
      char* parsed_end = nullptr;
      const double v = std::strtod(line.c_str() + start, &parsed_end);
      if (parsed_end == line.c_str() + start) {
        return false;
      }
      out = v;
      return true;
    }
    if (comma == std::string::npos) {
      break;
    }
    start = comma + 1;
    ++idx;
  }
  return false;
}

int field_count(const std::string& line) {
  int n = 1;
  for (char c : line) {
    if (c == ',') {
      ++n;
    }
  }
  // Ignore empty trailing fields from a final comma: "0.0,1.5," has two values.
  while (n > 1) {
    std::size_t start = 0;
    int idx = 0;
    while (idx < n - 1) {
      start = line.find(',', start) + 1;
      ++idx;
    }
    bool empty = true;
    for (std::size_t i = start; i < line.size(); ++i) {
      if (line[i] != ' ' && line[i] != '\t' && line[i] != '\r') {
        empty = false;
        break;
      }
    }
    if (!empty) {
      break;
    }
    --n;
  }
  return n;
}

bool load_csv(const std::string& path, std::vector<double>& samples, int column) {
  std::ifstream in(path);
  if (!in) {
    std::cerr << "failed to open " << path << "\n";
    return false;
  }
  std::string line;
  while (std::getline(in, line)) {
    if (line.empty()) {
      continue;
    }
    const int nfields = field_count(line);
    const int use = column >= 0 ? column : (nfields > 1 ? nfields - 1 : 0);
    double v = 0.0;
    if (!parse_field(line, use, v)) {
      continue;  // header or malformed row
    }
    samples.push_back(v);
  }
  if (samples.empty()) {
    std::cerr << "no samples read from " << path << "\n";
    return false;
  }
  return true;
}

std::ostream& open_out(const std::string& path, std::ofstream& file) {
  if (path.empty()) {
    return std::cout;
  }
  file.open(path);
  return file;
}

bool fill_synthetic(const Options& opt, std::vector<double>& samples) {
  if (!(opt.fs > 0.0) || !(opt.duration > 0.0)) {
    return false;
  }
  const int n = static_cast<int>(std::llround(opt.duration * opt.fs));
  samples.resize(static_cast<std::size_t>(n));
  if (opt.command == "emg") {
    biodsp::SyntheticEmg gen;
    biodsp::SyntheticEmgConfig cfg;
    cfg.fs = opt.fs;
    cfg.powerline_hz = opt.notch_hz;
    if (!gen.configure(cfg)) return false;
    for (int i = 0; i < n; ++i) samples[static_cast<std::size_t>(i)] = gen.next();
  } else if (opt.command == "eeg") {
    biodsp::SyntheticEeg gen;
    biodsp::SyntheticEegConfig cfg;
    cfg.fs = opt.fs;
    if (!gen.configure(cfg)) return false;
    for (int i = 0; i < n; ++i) samples[static_cast<std::size_t>(i)] = gen.next();
  } else {
    biodsp::SyntheticEcg gen;
    biodsp::SyntheticEcgConfig cfg;
    cfg.fs = opt.fs;
    cfg.powerline_hz = opt.notch_hz;
    if (!gen.configure(cfg)) return false;
    for (int i = 0; i < n; ++i) samples[static_cast<std::size_t>(i)] = gen.next();
  }
  return true;
}

int run_filter(const Options& opt, const std::vector<double>& x, std::ostream& out) {
  biodsp::ButterworthBandpass f;
  const double low = opt.low > 0.0 ? opt.low : 0.5;
  const double high = opt.high > 0.0 ? opt.high : 40.0;
  if (!f.configure(opt.fs, low, high, opt.order)) {
    std::cerr << "invalid bandpass configuration\n";
    return 1;
  }
  out << "filtered\n";
  for (double v : x) {
    out << f.process(v) << "\n";
  }
  return 0;
}

int run_notch(const Options& opt, const std::vector<double>& x, std::ostream& out) {
  biodsp::NotchFilter f;
  if (!f.configure(opt.fs, opt.freq, opt.q)) {
    std::cerr << "invalid notch configuration\n";
    return 1;
  }
  out << "filtered\n";
  for (double v : x) {
    out << f.process(v) << "\n";
  }
  return 0;
}

int run_ecg(const Options& opt, const std::vector<double>& x, std::ostream& out) {
  biodsp::EcgPipeline p;
  biodsp::EcgConfig cfg;
  cfg.fs = opt.fs;
  cfg.enable_notch = opt.notch != 0;
  cfg.notch_hz = opt.notch_hz;
  if (!p.configure(cfg)) {
    std::cerr << "invalid ECG configuration\n";
    return 1;
  }
  out << "index,raw,filtered,integrated,r_peak,r_index,bpm,rmssd_ms,sdnn_ms,artifacts\n";
  for (std::size_t i = 0; i < x.size(); ++i) {
    const auto s = p.process(x[i]);
    out << s.sample_index << "," << x[i] << "," << s.filtered << "," << s.integrated << ","
        << (s.r_peak ? 1 : 0) << "," << s.r_index << "," << s.bpm << "," << s.rmssd_ms << ","
        << s.sdnn_ms << "," << s.artifacts << "\n";
  }
  return 0;
}

int run_emg(const Options& opt, const std::vector<double>& x, std::ostream& out) {
  biodsp::EmgPipeline p;
  biodsp::EmgConfig cfg;
  cfg.fs = opt.fs;
  cfg.threshold = opt.threshold;
  cfg.enable_notch = opt.notch != 0;
  cfg.notch_hz = opt.notch_hz;
  if (!p.configure(cfg)) {
    std::cerr << "invalid EMG configuration\n";
    return 1;
  }
  out << "index,raw,filtered,rectified,envelope,active,onset,offset,artifacts\n";
  for (std::size_t i = 0; i < x.size(); ++i) {
    const auto s = p.process(x[i]);
    out << s.sample_index << "," << x[i] << "," << s.filtered << "," << s.rectified << ","
        << s.envelope << "," << (s.active ? 1 : 0) << "," << (s.onset ? 1 : 0) << ","
        << (s.offset ? 1 : 0) << "," << s.artifacts << "\n";
  }
  return 0;
}

template <std::size_t W>
int run_eeg_w(const Options& opt, const std::vector<double>& x, std::ostream& out) {
  biodsp::EegPipeline<W> p;
  biodsp::EegConfig cfg;
  cfg.fs = opt.fs;
  cfg.hop = opt.hop > 0 ? static_cast<std::size_t>(opt.hop) : 0;
  if (!p.configure(cfg)) {
    std::cerr << "invalid EEG configuration\n";
    return 1;
  }
  out << "index,raw,spectrum_ready,delta_abs,theta_abs,alpha_abs,beta_abs,gamma_abs,"
         "delta_rel,theta_rel,alpha_rel,beta_rel,gamma_rel,artifacts\n";
  for (std::size_t i = 0; i < x.size(); ++i) {
    const auto s = p.process(x[i]);
    out << s.sample_index << "," << x[i] << "," << (s.spectrum_ready ? 1 : 0) << ","
        << s.bands.delta_abs << "," << s.bands.theta_abs << "," << s.bands.alpha_abs << ","
        << s.bands.beta_abs << "," << s.bands.gamma_abs << "," << s.bands.delta_rel << ","
        << s.bands.theta_rel << "," << s.bands.alpha_rel << "," << s.bands.beta_rel << ","
        << s.bands.gamma_rel << "," << s.artifacts << "\n";
  }
  return 0;
}

int run_eeg(const Options& opt, const std::vector<double>& x, std::ostream& out) {
  switch (opt.window) {
    case 128:
      return run_eeg_w<128>(opt, x, out);
    case 256:
      return run_eeg_w<256>(opt, x, out);
    case 512:
      return run_eeg_w<512>(opt, x, out);
    case 1024:
      return run_eeg_w<1024>(opt, x, out);
    default:
      std::cerr << "window must be 128, 256, 512, or 1024\n";
      return 1;
  }
}

}  // namespace

int main(int argc, char** argv) {
  Options opt;
  if (!parse_args(argc, argv, opt)) {
    usage();
    return 1;
  }
  if (opt.fs <= 0.0) {
    if (opt.command == "emg") opt.fs = 1000.0;
    else if (opt.command == "eeg") opt.fs = 256.0;
    else opt.fs = 250.0;
  }

  std::vector<double> samples;
  if (opt.synthetic) {
    if (!fill_synthetic(opt, samples)) {
      std::cerr << "failed to generate synthetic signal\n";
      return 1;
    }
  } else if (!opt.input.empty()) {
    if (!load_csv(opt.input, samples, opt.column)) {
      return 1;
    }
  } else {
    usage();
    return 1;
  }

  std::ofstream file;
  std::ostream& out = open_out(opt.output, file);
  if (!opt.output.empty() && !file) {
    std::cerr << "failed to open output\n";
    return 1;
  }
  out.setf(std::ios::scientific);
  out.precision(16);

  if (opt.command == "filter") return run_filter(opt, samples, out);
  if (opt.command == "notch") return run_notch(opt, samples, out);
  if (opt.command == "ecg") return run_ecg(opt, samples, out);
  if (opt.command == "emg") return run_emg(opt, samples, out);
  if (opt.command == "eeg") return run_eeg(opt, samples, out);
  usage();
  return 1;
}
