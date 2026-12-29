#if defined(__linux__)
#ifndef _GNU_SOURCE
#define _GNU_SOURCE
#endif
#include <pthread.h>
#include <sched.h>
#endif
#include "exact/parallel.h"
#include <string>

#include <algorithm>
#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdlib>
#include <exception>
#include <mutex>
#include <thread>
#include <vector>

namespace mqm::exact {

namespace {

thread_local bool t_worker = false;

// One process-wide set of workers serving every open loop. A loop started from inside another loop's work (from a worker
// or from the thread that started the outer loop) is open like any other: its caller works through it, and workers with
// nothing to do join it. So when most of an outer loop's items are done and one long item remains, that item's own
// inner loops get the idle workers. (Before 2026-11-24 a loop from inside a worker ran on that worker alone; measured
// on SU(2) L12 rows, 4 threads: one multiplier space of 174 took 240 of the 270 s of their certification on one thread,
// the other three idle.) A waiting caller only waits: it never takes work of another loop, so the thread-local work
// counters a caller reads around a loop (plan::monomial_steps, modp::graded_stats) count that loop's work alone.
// MQM_POOL_FLAT=1 restores the old rule (a loop from inside a worker, or while another loop runs, runs on its caller).
class Pool {
 public:
  static Pool& get() {
    static Pool* pool = new Pool();  // never destroyed: idle workers wait on it until the process exits
    return *pool;
  }

  // threads <= 0: a leaf loop (parallel_leaf), as wide as the pool
  void run(std::size_t count, int threads, const std::function<void(std::size_t)>& work) {
    static const bool flat = std::getenv("MQM_POOL_FLAT") != nullptr;
    const bool leaf = threads <= 0;
    if (leaf) {
      std::lock_guard<std::mutex> lock(m_);
      threads = static_cast<int>(workers_.size()) + 1;
    }
    const std::size_t width = std::min<std::size_t>(count, static_cast<std::size_t>(std::max(1, threads)));
    if (width <= 1 || (flat && (t_worker || t_depth > 0))) {
      for (std::size_t i = 0; i < count; ++i) work(i);
      return;
    }
    Loop loop;
    loop.work = &work;
    loop.n = count;
    loop.seats = static_cast<int>(width) - 1;
    loop.leaf = leaf;
    {
      std::lock_guard<std::mutex> lock(m_);
      if (flat && !loops_.empty()) {  // another loop runs (from another thread): on the caller alone
        loop.seats = 0;
      } else if (!t_worker && t_depth == 0) {
        // only a loop from outside every loop adds workers: the process never runs more threads than its widest such loop
        while (workers_.size() + 1 < width) {
          const std::size_t k = workers_.size() + 1;  // worker k (the caller counts as 0)
          workers_.emplace_back([this, k] {
            pin_worker(k);
            serve();
          });
        }
      }
      loops_.push_back(&loop);
    }
    cv_.notify_all();
    ++t_depth;
    drain(loop);
    --t_depth;
    std::exception_ptr error;
    {
      std::unique_lock<std::mutex> lock(m_);
      loop.seats = 0;  // the caller is done: a worker that wakes late stays out
      cv_.wait(lock, [&] { return loop.busy == 0; });
      loops_.erase(std::find(loops_.begin(), loops_.end(), &loop));
      error = loop.error;
    }
    if (error) std::rethrow_exception(error);
  }

  // From a thread waiting on a lock (HelpingLock): the newest open leaf loop with a seat and work left, worked through
  // like a worker would. False when there is none.
  bool help() {
    Loop* pick = nullptr;
    {
      std::lock_guard<std::mutex> lock(m_);
      for (auto it = loops_.rbegin(); it != loops_.rend() && !pick; ++it)
        if ((*it)->leaf && (*it)->seats > 0 && (*it)->next.load() < (*it)->n) pick = *it;
      if (!pick) return false;
      --pick->seats;
      ++pick->busy;
    }
    drain(*pick);
    {
      std::lock_guard<std::mutex> lock(m_);
      if (--pick->busy == 0) cv_.notify_all();
    }
    return true;
  }

 private:
  struct Loop {
    const std::function<void(std::size_t)>* work = nullptr;
    std::size_t n = 0;
    std::atomic<std::size_t> next{0};
    std::exception_ptr error;
    int seats = 0;  // seats left for workers
    int busy = 0;   // workers inside
    bool leaf = false;  // helpers may join (parallel_leaf)
  };

  // 2026-12-02, build n46: MQM_POOL_PIN=1 -- worker k stays on the k-th CPU the process may use (the
  // caller, worker 0, is left free). A node of two packages and eight memory domains: a thread that moves leaves the
  // memory it touched first behind (its allocator arena, its caches), and the kernel's balancing then samples and moves
  // pages (hinting faults). Off by default: a process confined to fewer CPUs than threads, or sharing its CPUs with
  // another process, must not pin.
  static void pin_worker(std::size_t k) {
#if defined(__linux__)
    static const bool pin = std::getenv("MQM_POOL_PIN") != nullptr && std::string(std::getenv("MQM_POOL_PIN")) != "0";
    if (!pin) return;
    static const std::vector<int> cpus = [] {
      std::vector<int> v;
      cpu_set_t set;
      CPU_ZERO(&set);
      if (sched_getaffinity(0, sizeof set, &set) == 0)
        for (int c = 0; c < CPU_SETSIZE; ++c)
          if (CPU_ISSET(c, &set)) v.push_back(c);
      return v;
    }();
    if (cpus.empty() || k >= cpus.size()) return;  // more threads than CPUs: not pinned
    cpu_set_t one;
    CPU_ZERO(&one);
    CPU_SET(cpus[k], &one);
    pthread_setaffinity_np(pthread_self(), sizeof one, &one);
#else
    (void)k;
#endif
  }

  void drain(Loop& loop) {
    for (std::size_t i; (i = loop.next.fetch_add(1)) < loop.n;) {
      try {
        (*loop.work)(i);
      } catch (...) {
        std::lock_guard<std::mutex> lock(m_);
        if (!loop.error) loop.error = std::current_exception();
        loop.next = loop.n;  // stop handing out work
      }
    }
  }

  void serve() {
    t_worker = true;
    std::unique_lock<std::mutex> lock(m_);
    for (;;) {
      Loop* pick = nullptr;
      cv_.wait(lock, [&] {
        for (Loop* l : loops_)  // the oldest open loop with a seat and work left
          if (l->seats > 0 && l->next.load() < l->n) {
            pick = l;
            return true;
          }
        return false;
      });
      --pick->seats;
      ++pick->busy;
      lock.unlock();
      ++t_depth;
      drain(*pick);
      --t_depth;
      lock.lock();
      if (--pick->busy == 0) cv_.notify_all();
    }
  }

  static thread_local int t_depth;  // loops this thread is inside (as caller or worker)
  std::mutex m_;
  std::condition_variable cv_;
  std::vector<std::thread> workers_;
  std::vector<Loop*> loops_;  // open loops, oldest first
};

thread_local int Pool::t_depth = 0;

}  // namespace

void parallel_for(std::size_t n, int threads, const std::function<void(std::size_t)>& work) {
  Pool::get().run(n, threads, work);
}

void parallel_leaf(std::size_t n, const std::function<void(std::size_t)>& work) { Pool::get().run(n, 0, work); }

HelpingLock::HelpingLock(std::mutex& m) : m_(m) {
  // MQM_POOL_NO_HELP=1: a plain lock (the waiting threads sleep)
  static const bool plain = std::getenv("MQM_POOL_NO_HELP") != nullptr;
  if (plain) {
    m_.lock();
    return;
  }
  while (!m_.try_lock())
    if (!Pool::get().help()) std::this_thread::sleep_for(std::chrono::microseconds(200));
}

HelpingLock::~HelpingLock() { m_.unlock(); }

}  // namespace mqm::exact
