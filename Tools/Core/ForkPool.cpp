#include <Tools/Core/ForkPool.hpp>

#include <Integrator/numint/adaptive_stats.hpp>
#include <Tools/Core/ErrorMessage.hpp>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <exception>
#include <iostream>
#include <stdexcept>
#include <vector>

#include <sys/mman.h>
#include <sys/wait.h>
#include <unistd.h>

namespace nucqcd {

int default_processes() {
  const char *v = std::getenv("NUCQCD_CORES");
  const int n = v ? std::atoi(v) : 4;
  return n > 1 ? n : 1;
}

namespace {
// what a child reports besides the results: its share of the statistics of cube_adaptive
struct ChildReport {
  unsigned long calls, capped;
  double worst_rel_error;
  unsigned max_eval_seen;
};

// the shared memory region, unmapped at the end
struct SharedRegion {
  SharedRegion(std::size_t bytes) : size(bytes) {
    p = ::mmap(nullptr, size, PROT_READ | PROT_WRITE, MAP_SHARED | MAP_ANONYMOUS, -1, 0);
    if (p == MAP_FAILED) {
      p = nullptr;
      throw std::runtime_error(nucqcd::ErrorMessage() << "run_forked: could not map " << bytes << " bytes of shared memory");
    }
  }
  ~SharedRegion() { if (p) ::munmap(p, size); }
  SharedRegion(const SharedRegion &) = delete;
  SharedRegion &operator=(const SharedRegion &) = delete;
  void *p = nullptr;
  std::size_t size;
};
}  // namespace

void run_forked(std::size_t ntasks, int processes, std::size_t nvalues,
                const std::function<void(std::size_t, double *)> &compute,
                const std::function<void(std::size_t, const double *)> &store) {
  const std::size_t nproc = std::min<std::size_t>(processes > 1 ? processes : 1, ntasks);
  if (nproc <= 1) {
    std::vector<double> out(nvalues);
    for (std::size_t t = 0; t < ntasks; t++) {
      compute(t, out.data());
      store(t, out.data());
    }
    return;
  }

  // shared memory: the results of all tasks, a report and a status for each child (index 0 is the calling process, unused)
  SharedRegion region(ntasks * nvalues * sizeof(double) + nproc * (sizeof(ChildReport) + sizeof(int)));
  double *results = static_cast<double *>(region.p);
  ChildReport *reports = reinterpret_cast<ChildReport *>(results + ntasks * nvalues);
  int *status = reinterpret_cast<int *>(reports + nproc);
  std::fill(status, status + nproc, 0);

  std::cout.flush();
  std::cerr.flush();
  std::vector<pid_t> pids(nproc, -1);
  for (std::size_t c = 1; c < nproc; c++) {
    const pid_t pid = ::fork();
    if (pid < 0) continue;  // could not fork: the calling process does the share of this child below
    if (pid == 0) {
      // child: its own statistics, no warning (the calling process prints one), and no atexit handlers (_exit): they would
      // write the footer of the run log
      numint::AdaptiveStats &s = numint::adaptive_stats();
      s.reset();
      s.warn = false;
      int st = 0;
      try {
        for (std::size_t t = c; t < ntasks; t += nproc) compute(t, results + t * nvalues);
      } catch (const std::exception &e) {
        std::cerr << "run_forked: worker " << c << " failed: " << e.what() << std::endl;
        st = 1;
      } catch (...) {
        std::cerr << "run_forked: worker " << c << " failed" << std::endl;
        st = 1;
      }
      reports[c] = {s.calls.load(), s.capped.load(), s.worst_rel_error.load(), s.max_eval_seen.load()};
      status[c] = st;
      std::cout.flush();
      std::cerr.flush();
      ::_exit(st);
    }
    pids[c] = pid;
  }

  // the calling process does its own share (and that of the children it could not start)
  std::exception_ptr failure;
  try {
    for (std::size_t c = 0; c < nproc; c++) {
      if (c != 0 && pids[c] > 0) continue;
      for (std::size_t t = c; t < ntasks; t += nproc) compute(t, results + t * nvalues);
    }
  } catch (...) {
    failure = std::current_exception();
  }

  // wait for all children (also after a failure: no zombies)
  std::string childError;
  numint::AdaptiveStats &stats = numint::adaptive_stats();
  unsigned long extra_capped = 0;
  double worst = 0.;
  unsigned maxeval = 0;
  for (std::size_t c = 1; c < nproc; c++) {
    if (pids[c] <= 0) continue;
    int wstatus = 0;
    if (::waitpid(pids[c], &wstatus, 0) < 0 || !WIFEXITED(wstatus) || WEXITSTATUS(wstatus) != 0 || status[c] != 0) {
      childError = nucqcd::ErrorMessage() << "run_forked: worker process " << c << " failed"
                                          << (WIFSIGNALED(wstatus) ? " (killed by a signal)" : "");
      continue;
    }
    stats.calls += reports[c].calls;
    stats.capped += reports[c].capped;
    extra_capped += reports[c].capped;
    worst = std::max(worst, reports[c].worst_rel_error);
    maxeval = std::max(maxeval, reports[c].max_eval_seen);
  }
  if (failure) std::rethrow_exception(failure);
  if (!childError.empty()) throw std::runtime_error(childError);
  if (extra_capped > 0) numint::adaptive_merge(worst, maxeval);

  for (std::size_t t = 0; t < ntasks; t++) store(t, results + t * nvalues);
}

}  // namespace nucqcd
