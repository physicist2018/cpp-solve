// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 Шмирко Константин Александрович <kshmirko@dvo.ru>
#pragma once

#include <atomic>
#include <functional>
#include <stdexcept>
#include <string>

namespace csolve {

// Stages reported to the GUI / progress listeners.
enum class Stage { Prepare, Design, Scan, Output, Spectra, Done };

struct Progress {
  Stage stage = Stage::Prepare;
  double fraction = -1.0;  // < 0 means indeterminate
  std::string message;
};

// Cooperative cancellation shared between the UI and the solver. The solver
// checks it in the hot loops; throwing RunCancelled unwinds back to the worker.
struct CancelToken {
  std::atomic<bool> cancelled{false};

  void cancel() { cancelled.store(true, std::memory_order_relaxed); }
  [[nodiscard]] bool isCancelled() const {
    return cancelled.load(std::memory_order_relaxed);
  }
};

class RunCancelled : public std::runtime_error {
 public:
  RunCancelled() : std::runtime_error("run cancelled") {}
};

using ProgressFn = std::function<void(const Progress&)>;
// Fraction-only callback used inside the solver loops.
using FractionFn = std::function<void(double)>;

inline void throwIfCancelled(const CancelToken* cancel) {
  if (cancel != nullptr && cancel->isCancelled()) throw RunCancelled();
}

inline void reportProgress(const ProgressFn& fn, Stage stage, double fraction,
                           const std::string& message = {}) {
  if (fn) fn(Progress{stage, fraction, message});
}

inline void reportFraction(const FractionFn& fn, double fraction) {
  if (fn) fn(fraction);
}

}  // namespace csolve
