/**
 * @file integration_method.hpp
 * @brief The choice between the multidimensional integrators numint::cube_romb and numint::cube_adaptive
 *
 * Header-only and without dependencies, so that classes that only store the choice do not have to include
 * numint.hpp. The dispatch itself is numint::cube in Integrator/numint/cube.hpp.
 */

#ifndef NUMINT_INTEGRATION_METHOD_HPP
#define NUMINT_INTEGRATION_METHOD_HPP 1

#include <string>

#include <Integrator/numint/macros.hpp>

OPEN_NUMINT_NAMESPACE

/*! Which multidimensional integrator to use. The values 1 and 2 are the integers that the classes took as an
 * `integrator` option before 2026-11; they are part of the names of the cached Glauber grids (`intgr2`, `integr2`), so
 * they must not change. 0, the old nested Romberg of `rombergerN`, was removed in 2026-11. The Cuba methods (3 to 6)
 * are deterministic only with `CubaOptions::seed` = 0 (Sobol sequence) for Vegas, Suave and Divonne, and Cuba forks
 * `CUBACORES` workers for each call (set `CUBACORES=1` when the calls are already spread over processes, as in the
 * Glauber grids with `NUCQCD_CORES` > 1).
 */
enum class IntegrationMethod {
  Romberg = 1,   /*!< numint::cube_romb, nested Romberg */
  Adaptive = 2,  /*!< numint::cube_adaptive, adaptive cubature (what the tests and the published results use) */
  Cuhre = 3,     /*!< numint::cuhre, Cuba's deterministic adaptive cubature (Genz-Malik rules) */
  Vegas = 4,     /*!< numint::vegas, Cuba's Monte Carlo with importance sampling */
  Suave = 5,     /*!< numint::suave, Cuba's Monte Carlo with subregion sampling */
  Divonne = 6    /*!< numint::divonne, Cuba's stratified sampling with a peak search; the fastest for the A(e,e'p) amplitude (docs/integrator_benchmark.md, Part D), unreliable error estimate at tight precision */
};

/*! The integer that stands for a method, as used in the cache file names of the grids
 * \param method the method
 * \return 1 for IntegrationMethod::Romberg, 2 for IntegrationMethod::Adaptive
 */
constexpr int method_flag(IntegrationMethod method) { return static_cast<int>(method); }

/*! The algorithm-specific parameters of the Cuba methods of numint::cube (IntegrationMethod::Cuhre, Vegas, Suave,
 * Divonne), with the defaults of the Cuba manual (v4.2) except `nnew`. Not used by Romberg and Adaptive. */
struct CubaOptions {
  std::string statefile;   /*!< file for Cuba's checkpoints (all four methods; empty = none) */
  int flags = 0;           /*!< Cuba flags (verbosity level in the lowest two bits, ...; 0 = silent) */
  int seed = 0;            /*!< Vegas, Suave, Divonne: 0 = Sobol quasi-random numbers (reproducible), > 0 = Mersenne Twister with this seed */
  int key = 0;             /*!< Cuhre: cubature rule (0 = default of Cuba for the dimension, or 7, 9, 11, 13 where allowed) */
  int nstart = 1000;       /*!< Vegas: samples of the first iteration */
  int nincrease = 500;     /*!< Vegas: increase of the samples per iteration */
  int nbatch = 1000;       /*!< Vegas: samples per batch */
  int gridno = 0;          /*!< Vegas: slot of the internal grid memory (0 = none) */
  int nnew = 5000;         /*!< Suave: new samples per subdivision (Cuba's default is 1000, which gave a result 5 sigma off with `prob` = 1 on a smooth 4D Gaussian; 5000 is what the programs and tests use) */
  int nmin = 2;            /*!< Suave: minimum samples a region needs to be split */
  double flatness = 25.;   /*!< Suave: how flat the integrand is assumed (lower is more careful) */
  int key1 = 47;           /*!< Divonne: sampling rule of the partitioning phase */
  int key2 = 1;            /*!< Divonne: sampling rule of the final integration */
  int key3 = 1;            /*!< Divonne: strategy for the refinement phase */
  int maxpass = 5;         /*!< Divonne: maximum number of passes of the partitioning */
  double border = 0.;      /*!< Divonne: width of the border of the integration region */
  double maxchisq = 10.;   /*!< Divonne: chi-square limit for the sampling */
  double mindeviation = 0.25;  /*!< Divonne: threshold for the refinement of a region */
};

/*! The arguments of a call of numint::cube: the method and the precisions of the integral */
struct IntegrationOptions {
  IntegrationMethod method;  /*!< which integrator */
  double epsabs;             /*!< absolute precision */
  double epsrel;             /*!< relative precision */
  int min_eval;              /*!< minimum number of function evaluations, only used by IntegrationMethod::Adaptive and the Cuba methods */
  int max_eval;              /*!< maximum number of function evaluations (0 = no limit for IntegrationMethod::Adaptive; must be > 0 for the Cuba methods) */
  CubaOptions cuba = {};     /*!< parameters of the Cuba methods */
};

CLOSE_NUMINT_NAMESPACE

#endif
