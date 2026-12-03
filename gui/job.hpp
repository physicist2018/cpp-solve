// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <atomic>
#include <deque>
#include <memory>
#include <mutex>
#include <optional>
#include <ostream>
#include <streambuf>
#include <string>
#include <thread>
#include <utility>
#include <vector>

#include "args.hpp"
#include "batch.hpp"
#include "json.hpp"
#include "progress.hpp"
#include "service.hpp"
#include "worker_thread.hpp"

namespace gui {

struct LogLine {
  std::string text;
  bool warning = false;
};

struct LogBuffer {
  std::mutex mu;
  std::deque<LogLine> lines;
  std::string pending;
};

// std::streambuf that turns console output into lines in a shared queue. Both
// the normal and the warning streams write to the same queue to keep ordering.
class LogStream : public std::streambuf {
 public:
  LogStream(std::shared_ptr<LogBuffer> buf, bool warning)
      : buf_(std::move(buf)), warning_(warning) {}

 protected:
  std::streamsize xsputn(const char* s, std::streamsize n) override;
  int overflow(int c) override;

 private:
  void append(const char* s, std::size_t n);
  std::shared_ptr<LogBuffer> buf_;
  bool warning_;
};

enum class JobKind { Single, Batch };

// Runs one solver job on a worker thread. The UI must create it on the main
// thread and poll it from the frame loop; results are moved out after the
// worker finishes.
class Job {
 public:
  Job();
  ~Job();

  Job(const Job&) = delete;
  Job& operator=(const Job&) = delete;

  bool running() const { return running_.load(std::memory_order_acquire); }
  bool finished() const { return finished_.load(std::memory_order_acquire); }
  JobKind kind() const { return kind_; }

  void startSingle(const csolve::Args& args,
                   const csolve::MeasurementInput& input, bool demo);
  void startBatch(const csolve::Args& args);

  void cancel();
  // Join the worker if it has finished; cheap to call every frame.
  void joinIfDone();
  void join();

  std::vector<LogLine> takeLog();
  void clearLog();

  csolve::Progress progress() const;
  std::string error() const;

  std::optional<csolve::RunResult> takeResult();
  std::optional<csolve::BatchResult> takeBatchResult();

 private:
  void clearResults();

  std::shared_ptr<LogBuffer> log_ = std::make_shared<LogBuffer>();
  LogStream outStream_{log_, false};
  LogStream errStream_{log_, true};
  std::ostream out_{&outStream_};
  std::ostream err_{&errStream_};

  WorkerThread worker_;
  std::atomic<bool> running_{false};
  std::atomic<bool> finished_{false};
  JobKind kind_ = JobKind::Single;
  csolve::CancelToken cancelToken_;

  mutable std::mutex progressMu_;
  csolve::Progress progress_{};

  mutable std::mutex resultMu_;
  std::optional<csolve::RunResult> result_;
  std::optional<csolve::BatchResult> batch_;
  std::string error_;
};

}  // namespace gui
