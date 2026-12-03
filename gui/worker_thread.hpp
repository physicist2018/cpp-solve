// SPDX-License-Identifier: GPL-3.0-or-later
#pragma once

#include <cstddef>
#include <functional>
#include <stdexcept>
#include <utility>

#if defined(_WIN32)
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <process.h>
#include <windows.h>
#else
#include <pthread.h>
#endif

namespace gui {

// std::thread uses the platform default stack (512 KiB on macOS), which is too
// small for the solver's stack-allocated Eigen matrices. This wrapper creates a
// worker with a large, explicit stack on POSIX and Windows.
class WorkerThread {
 public:
  WorkerThread() = default;
  ~WorkerThread() { join(); }

  WorkerThread(const WorkerThread&) = delete;
  WorkerThread& operator=(const WorkerThread&) = delete;

  void start(std::function<void()> fn) {
    if (joinable()) join();
    auto* task = new std::function<void()>(std::move(fn));
#if defined(_WIN32)
    handle_ = reinterpret_cast<HANDLE>(
        _beginthreadex(nullptr, static_cast<unsigned>(kStackBytes),
                       &WorkerThread::entryWin, task, 0, nullptr));
    if (handle_ == nullptr) {
      delete task;
      throw std::runtime_error("failed to create worker thread");
    }
#else
    pthread_attr_t attr;
    if (pthread_attr_init(&attr) != 0) {
      delete task;
      throw std::runtime_error("failed to initialize pthread attributes");
    }
    pthread_attr_setstacksize(&attr, kStackBytes);
    const int rc =
        pthread_create(&thread_, &attr, &WorkerThread::entryPosix, task);
    pthread_attr_destroy(&attr);
    if (rc != 0) {
      delete task;
      throw std::runtime_error("failed to create worker thread");
    }
    joinable_ = true;
#endif
  }

  [[nodiscard]] bool joinable() const {
#if defined(_WIN32)
    return handle_ != nullptr;
#else
    return joinable_;
#endif
  }

  void join() {
#if defined(_WIN32)
    if (handle_ != nullptr) {
      WaitForSingleObject(handle_, INFINITE);
      CloseHandle(handle_);
      handle_ = nullptr;
    }
#else
    if (joinable_) {
      pthread_join(thread_, nullptr);
      joinable_ = false;
    }
#endif
  }

 private:
  static constexpr std::size_t kStackBytes = 32u * 1024u * 1024u;

#if defined(_WIN32)
  static unsigned __stdcall entryWin(void* p) {
    auto* fn = static_cast<std::function<void()>*>(p);
    (*fn)();
    delete fn;
    return 0;
  }
  HANDLE handle_ = nullptr;
#else
  static void* entryPosix(void* p) {
    auto* fn = static_cast<std::function<void()>*>(p);
    (*fn)();
    delete fn;
    return nullptr;
  }
  pthread_t thread_{};
  bool joinable_ = false;
#endif
};

}  // namespace gui
