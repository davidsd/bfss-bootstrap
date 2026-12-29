#pragma once
// A process-wide pool of worker threads for the engine's data-parallel loops. The workers persist across calls, so their
// thread-local caches (contraction plans, primitive tensors, symmetric-group tables) persist with them: steps that
// started threads per batch of work rebuilt those caches per batch (measured: SU(3) L8 rows spent 5% of their time
// rebuilding one Clifford matrix per new thread). In this layer because every layer may use it.
#include <cstddef>
#include <functional>
#include <mutex>

namespace mqm::exact {

// work(i) for every i in [0, n), each once and in any order, on up to `threads` threads (the caller among them);
// returns when all are done and rethrows the first exception a call threw. A loop started from inside another loop's
// work is served by its caller and by whatever workers are idle (parallel.cpp; MQM_POOL_FLAT=1: by its caller alone).
void parallel_for(std::size_t n, int threads, const std::function<void(std::size_t)>& work);

// A LEAF loop (2026-11-24): work(i) for every i in [0, n) on the caller, on idle workers and on threads
// waiting in a HelpingLock. Its work must be self-contained arithmetic on what it captures: no thread-local state, no
// lock, no loop of its own, since a helping thread runs it in the middle of its own suspended work. For the long
// computations made under a lock that many threads wait on (plan/open_coordinates.cpp: one weight space's kernels,
// measured SU(2) L15 Gram: one core busy for 45 min in such a space, 15 threads waiting on its lock).
void parallel_leaf(std::size_t n, const std::function<void(std::size_t)>& work);

// Locks a mutex like std::lock_guard; while the mutex is held elsewhere the thread works through open leaf loops
// (those of the holder, typically) instead of sleeping.
class HelpingLock {
 public:
  explicit HelpingLock(std::mutex& m);
  ~HelpingLock();
  HelpingLock(const HelpingLock&) = delete;
  HelpingLock& operator=(const HelpingLock&) = delete;

 private:
  std::mutex& m_;
};

}  // namespace mqm::exact
