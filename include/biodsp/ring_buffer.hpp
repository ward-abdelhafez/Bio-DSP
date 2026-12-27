#pragma once

#include <array>
#include <cstddef>

namespace biodsp {

template <typename T, std::size_t Capacity>
class RingBuffer {
  static_assert(Capacity >= 1, "RingBuffer capacity must be at least 1");

 public:
  static constexpr std::size_t capacity = Capacity;

  void clear() noexcept {
    head_ = 0;
    size_ = 0;
  }

  [[nodiscard]] std::size_t size() const noexcept { return size_; }
  [[nodiscard]] bool empty() const noexcept { return size_ == 0; }
  [[nodiscard]] bool full() const noexcept { return size_ == Capacity; }

  bool push(const T& value) noexcept {
    if (full()) {
      return false;
    }
    data_[head_] = value;
    head_ = (head_ + 1) % Capacity;
    ++size_;
    return true;
  }

  void push_overwrite(const T& value) noexcept {
    data_[head_] = value;
    head_ = (head_ + 1) % Capacity;
    if (size_ < Capacity) {
      ++size_;
    }
  }

  bool pop(T& out) noexcept {
    if (empty()) {
      return false;
    }
    out = data_[tail()];
    --size_;
    return true;
  }

  [[nodiscard]] const T& operator[](std::size_t i) const noexcept {
    return data_[(tail() + i) % Capacity];
  }

  [[nodiscard]] T& operator[](std::size_t i) noexcept {
    return data_[(tail() + i) % Capacity];
  }

  [[nodiscard]] const T& newest() const noexcept {
    return data_[(head_ + Capacity - 1) % Capacity];
  }

 private:
  [[nodiscard]] std::size_t tail() const noexcept {
    return (head_ + Capacity - size_) % Capacity;
  }

  std::array<T, Capacity> data_{};
  std::size_t head_ = 0;
  std::size_t size_ = 0;
};

}  // namespace biodsp
