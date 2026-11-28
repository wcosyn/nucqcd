/*!
 * \file ForkPool.hpp
 * \brief Running independent tasks in forked worker processes (run_forked, default_processes)
 */
#ifndef NUCQCD_FORKPOOL_H
#define NUCQCD_FORKPOOL_H

#include <cstddef>
#include <functional>

namespace nucqcd {

/*! the number of worker processes the grid computations use by default: the environment variable NUCQCD_CORES (at least 1;
 * NUCQCD_CORES=1 computes in one process), 4 if it is not set */
int default_processes();

/*! Runs ntasks independent tasks in up to `processes` processes: the calling process and processes-1 forked children.
 *
 * Why processes and not threads: the integrands of the Glauber grids read the hit point from members of the grid and of the
 * particles and the correlation grid keeps its interpolation state in members, so one object cannot be used by two threads;
 * a forked child has its own copy of everything (copy on write) and needs no changes there, the way Cuba runs its workers.
 *
 * `compute(task, out)` runs in a child (or in the calling process: the tasks are dealt out round robin) and writes nvalues
 * doubles of results of the task to out; `store(task, in)` then runs in the calling process, in the order of the tasks, with
 * the results of every task. The results travel through shared memory, so they must be plain doubles. What a task changes
 * in its own process (members of objects, static variables) is lost with a child; the counts of numint::adaptive_stats()
 * are added up, and a warning of cube_adaptive is printed once, by the calling process. Output of a child to cout or cerr
 * appears as usual (flushed at its end).
 * With processes <= 1 or a single task nothing is forked: compute and store are called one after the other in this process.
 * \param ntasks number of tasks \param processes number of processes \param nvalues number of doubles of results per task
 * \param compute the task, see above \param store takes over the results of a task, see above
 * \throw std::runtime_error if a child failed (an exception or a signal; the message says so) or the shared memory could not be mapped
 */
void run_forked(std::size_t ntasks, int processes, std::size_t nvalues,
                const std::function<void(std::size_t task, double *out)> &compute,
                const std::function<void(std::size_t task, const double *in)> &store);

}  // namespace nucqcd

#endif
