// SPDX-License-Identifier: GPL-3.0-or-later
#include "job.hpp"

#include <utility>

#include "console.hpp"

namespace gui {

void LogStream::append(const char* s, std::size_t n) {
  std::lock_guard<std::mutex> lk(buf_->mu);
  for (std::size_t i = 0; i < n; ++i) {
    const char c = s[i];
    if (c == '\n') {
      buf_->lines.push_back(LogLine{buf_->pending, warning_});
      buf_->pending.clear();
    } else if (c != '\r') {
      buf_->pending.push_back(c);
    }
  }
}

std::streamsize LogStream::xsputn(const char* s, std::streamsize n) {
  if (n > 0) append(s, static_cast<std::size_t>(n));
  return n;
}

int LogStream::overflow(int c) {
  if (c == traits_type::eof()) return 0;
  const char ch = static_cast<char>(c);
  append(&ch, 1);
  return c;
}

Job::Job() = default;

Job::~Job() { join(); }

void Job::clearResults() {
  std::lock_guard<std::mutex> lk(resultMu_);
  result_.reset();
  batch_.reset();
  error_.clear();
}

void Job::startSingle(const csolve::Args& args,
                      const csolve::MeasurementInput& input, bool demo) {
  if (running_.load(std::memory_order_acquire)) return;
  joinIfDone();
  clearResults();
  clearLog();
  cancelToken_.cancelled.store(false, std::memory_order_relaxed);
  {
    std::lock_guard<std::mutex> lk(progressMu_);
    progress_ = csolve::Progress{};
  }
  kind_ = JobKind::Single;
  finished_.store(false, std::memory_order_release);
  running_.store(true, std::memory_order_release);

  try {
    worker_.start([this, args, input, demo]() {
    try {
      csolve::Console con(out_, err_, false);
      csolve::RunRequest req;
      req.args = args;
      req.input = input;
      req.demo = demo;
      csolve::RunResult r = csolve::computeRun(
          req, con, &cancelToken_, [this](const csolve::Progress& p) {
            std::lock_guard<std::mutex> lk(progressMu_);
            progress_ = p;
          });
      {
        std::lock_guard<std::mutex> lk(resultMu_);
        result_ = std::move(r);
      }
    } catch (const csolve::RunCancelled&) {
      err_ << "[отменено]\n";
    } catch (const std::exception& e) {
      {
        std::lock_guard<std::mutex> lk(resultMu_);
        error_ = e.what();
      }
      err_ << "error: " << e.what() << "\n";
    }
    finished_.store(true, std::memory_order_release);
    running_.store(false, std::memory_order_release);
    });
  } catch (const std::exception& e) {
    {
      std::lock_guard<std::mutex> lk(resultMu_);
      error_ = e.what();
    }
    err_ << "error: " << e.what() << "\n";
    finished_.store(true, std::memory_order_release);
    running_.store(false, std::memory_order_release);
  }
}

void Job::startBatch(const csolve::Args& args) {
  if (running_.load(std::memory_order_acquire)) return;
  joinIfDone();
  clearResults();
  clearLog();
  cancelToken_.cancelled.store(false, std::memory_order_relaxed);
  {
    std::lock_guard<std::mutex> lk(progressMu_);
    progress_ = csolve::Progress{};
  }
  kind_ = JobKind::Batch;
  finished_.store(false, std::memory_order_release);
  running_.store(true, std::memory_order_release);

  try {
    worker_.start([this, args]() {
    try {
      csolve::Console con(out_, err_, false);
      csolve::BatchResult br;
      csolve::runBatch(
          args, con, &br, &cancelToken_, [this](const csolve::Progress& p) {
            std::lock_guard<std::mutex> lk(progressMu_);
            progress_ = p;
          });
      {
        std::lock_guard<std::mutex> lk(resultMu_);
        batch_ = std::move(br);
      }
    } catch (const csolve::RunCancelled&) {
      err_ << "[отменено]\n";
    } catch (const std::exception& e) {
      {
        std::lock_guard<std::mutex> lk(resultMu_);
        error_ = e.what();
      }
      err_ << "error: " << e.what() << "\n";
    }
    finished_.store(true, std::memory_order_release);
    running_.store(false, std::memory_order_release);
    });
  } catch (const std::exception& e) {
    {
      std::lock_guard<std::mutex> lk(resultMu_);
      error_ = e.what();
    }
    err_ << "error: " << e.what() << "\n";
    finished_.store(true, std::memory_order_release);
    running_.store(false, std::memory_order_release);
  }
}

void Job::cancel() { cancelToken_.cancel(); }

void Job::joinIfDone() {
  if (finished_.load(std::memory_order_acquire) && worker_.joinable())
    worker_.join();
}

void Job::join() {
  cancel();
  if (worker_.joinable()) worker_.join();
  running_.store(false, std::memory_order_release);
}

std::vector<LogLine> Job::takeLog() {
  std::vector<LogLine> out;
  std::lock_guard<std::mutex> lk(log_->mu);
  out.reserve(log_->lines.size());
  while (!log_->lines.empty()) {
    out.push_back(std::move(log_->lines.front()));
    log_->lines.pop_front();
  }
  return out;
}

void Job::clearLog() {
  std::lock_guard<std::mutex> lk(log_->mu);
  log_->lines.clear();
  log_->pending.clear();
}

csolve::Progress Job::progress() const {
  std::lock_guard<std::mutex> lk(progressMu_);
  return progress_;
}

std::string Job::error() const {
  std::lock_guard<std::mutex> lk(resultMu_);
  return error_;
}

std::optional<csolve::RunResult> Job::takeResult() {
  joinIfDone();
  std::lock_guard<std::mutex> lk(resultMu_);
  std::optional<csolve::RunResult> out = std::move(result_);
  result_.reset();
  return out;
}

std::optional<csolve::BatchResult> Job::takeBatchResult() {
  joinIfDone();
  std::lock_guard<std::mutex> lk(resultMu_);
  std::optional<csolve::BatchResult> out = std::move(batch_);
  batch_.reset();
  return out;
}

}  // namespace gui
