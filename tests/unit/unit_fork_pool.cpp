// Tools/Core/ForkPool.hpp: independent tasks in forked worker processes.
#include <test_support.hpp>

#include <Integrator/numint/adaptive_stats.hpp>
#include <Tools/Core/ForkPool.hpp>

#include <catch2/catch_test_macros.hpp>
#include <cstdlib>
#include <stdexcept>
#include <vector>
#include <unistd.h>
using namespace nucqcd;

TEST_CASE("run_forked gives every task its results, in any number of processes", "[forkpool]") {
  for (int processes : {1, 2, 3, 8}) {
    for (std::size_t ntasks : {0, 1, 2, 7, 20}) {
      std::vector<double> got(ntasks * 2, -1.);
      std::vector<int> stored;
      run_forked(ntasks, processes, 2,
                 [](std::size_t t, double *out) { out[0] = double(t); out[1] = 0.5 * t + 1.; },
                 [&](std::size_t t, const double *in) { got[2 * t] = in[0]; got[2 * t + 1] = in[1]; stored.push_back(int(t)); });
      REQUIRE(stored.size() == ntasks);
      for (std::size_t t = 0; t < ntasks; t++) {
        CHECK(stored[t] == int(t));  // stored in the order of the tasks
        CHECK(got[2 * t] == double(t));
        CHECK(got[2 * t + 1] == 0.5 * t + 1.);
      }
    }
  }
}

TEST_CASE("run_forked: the tasks run in other processes, what they change there stays there", "[forkpool]") {
  int counter = 0;
  const pid_t parent = getpid();
  std::vector<double> pids(6);
  run_forked(6, 3, 1, [&](std::size_t, double *out) { counter++; out[0] = double(getpid()); },
             [&](std::size_t t, const double *in) { pids[t] = in[0]; });
  int others = 0;
  for (double p : pids) others += (p != double(parent));
  CHECK(others == 4);  // tasks 1, 2, 4, 5 are the share of the two children, 0 and 3 that of the calling process
  CHECK(counter == 2);  // only the tasks of the calling process changed its memory
}

TEST_CASE("run_forked: a failing task is an exception in the caller", "[forkpool]") {
  // in a child
  CHECK_THROWS_AS(run_forked(4, 2, 1, [](std::size_t t, double *) { if (t == 1) throw std::runtime_error("boom"); },
                             [](std::size_t, const double *) {}), std::runtime_error);
  // in the calling process, after the children were waited for
  CHECK_THROWS_AS(run_forked(4, 2, 1, [](std::size_t t, double *) { if (t == 0) throw std::logic_error("boom"); },
                             [](std::size_t, const double *) {}), std::logic_error);
  // a child that dies
  CHECK_THROWS_AS(run_forked(4, 2, 1, [](std::size_t t, double *) { if (t == 1) _exit(3); },
                             [](std::size_t, const double *) {}), std::runtime_error);
}

TEST_CASE("run_forked adds up the statistics of cube_adaptive of the children", "[forkpool]") {
  numint::AdaptiveStats &s = numint::adaptive_stats();
  s.reset();
  s.warn = false;
  const double val = 1., err = 0.5;  // does not reach 1e-3: capped
  run_forked(8, 4, 1, [&](std::size_t, double *out) { numint::adaptive_record(1, &val, &err, 1e-12, 1e-3, 100); out[0] = 0.; },
             [](std::size_t, const double *) {});
  CHECK(s.calls == 8);
  CHECK(s.capped == 8);
  CHECK(s.max_eval_seen == 100);
  s.reset();
  s.warn = true;
}

TEST_CASE("default_processes reads NUCQCD_CORES", "[forkpool]") {
  unsetenv("NUCQCD_CORES");
  CHECK(default_processes() == 4);
  setenv("NUCQCD_CORES", "1", 1);
  CHECK(default_processes() == 1);
  setenv("NUCQCD_CORES", "4", 1);
  CHECK(default_processes() == 4);
  setenv("NUCQCD_CORES", "0", 1);
  CHECK(default_processes() == 1);
  unsetenv("NUCQCD_CORES");
}
