/**
 * @file cube.hpp
 * @brief numint::cube: one call for numint::cube_romb, numint::cube_adaptive and the Cuba methods, chosen by IntegrationOptions, with an optional error estimate
 */

#ifndef NUMINT_CUBE_HPP
#define NUMINT_CUBE_HPP 1

#include <stdexcept>
#include <type_traits>

#include <Integrator/numint/integration_method.hpp>
#include <Integrator/numint/numint.hpp>
#include <Integrator/numint/numint2Cuba.hpp>

OPEN_NUMINT_NAMESPACE

/*! Wraps any callable `fn(const numint::array<double,N> &x, T &ret)` (a lambda, for example) in an mdfunction, the
 * functor type of all numint routines: the function pointer is a small trampoline and the parameter points to \p fn, so
 * \p fn must outlive the returned functor. This replaces the struct with a static `exec` and the two assignments
 * `mdf.func`, `mdf.param` that each integrand needed.
 * \tparam T the result type: double, dcomplex, vector_d or vector_z
 * \tparam N the number of dimensions
 * \param fn the callable; it writes the value at \p x into \p ret (a vector result has to be sized by \p fn)
 */
template <typename T, unsigned N, typename Fn>
mdfunction<T,N> make_mdfunction(Fn &fn) {
  mdfunction<T,N> mdf;
  mdf.func = [](const numint::array<double,N> &x, void *param, T &ret) { (*static_cast<Fn *>(param))(x, ret); };
  mdf.param = const_cast<void *>(static_cast<const void *>(&fn));
  return mdf;
}

/*! What numint::cube reports besides the result (an optional last argument of every form of numint::cube)
 * \tparam T the type of the result (double, dcomplex, vector_d or vector_z)
 */
template <typename T>
struct IntegrationReport {
  T error{};       /*!< estimate of the absolute error, in the type of the result (for a complex result the errors of the real and
                    * imaginary parts): Romberg: the change from the previous refinement level; Adaptive: hcubature's estimate;
                    * the Cuba methods: Cuba's estimate (statistical for Vegas and Suave) */
  T prob{};        /*!< Cuba's chi-square probability (Vegas, Suave, Divonne; close to 1 means the error estimate is not reliable;
                    * Cuhre gives 0); value-initialised (0, or an empty vector) for Romberg and Adaptive */
  int nregions = 0;  /*!< number of subregions (Cuhre, Suave, Divonne; 0 for the other methods) */
};

/*! The report of the Cuba methods, the same type as that of all methods (kept as a name for the earlier code) */
template <typename T>
using CubaReport = IntegrationReport<T>;

/*! The Cuba methods of numint::cube: one call of numint::cuhre, vegas, suave or divonne with the parameters of
 * IntegrationOptions::cuba (including the state file) and \p nvec = 1. The error estimate and the probability that Cuba returns are
 * passed on in \p report, if given. Cuba forks `CUBACORES` workers per call, see IntegrationMethod.
 * \param options method (one of the Cuba methods), precisions, min_eval, max_eval (> 0) and the Cuba parameters
 * \param f the functor to integrate
 * \param a lower limits
 * \param b upper limits
 * \param result the integral value
 * \param neval value incremented with the number of function evaluations
 * \param report if not null, filled with the error estimate, `prob` and number of regions of Cuba
 * \return Cuba's `fail`: 0 when the precision was reached, 1 when max_eval was too small, < 0 for an invalid input
 * \throw std::invalid_argument for max_eval <= 0 or a method that is not a Cuba method
 */
template <typename T, unsigned N>
int cube_cuba(const IntegrationOptions &options, const mdfunction<T,N> &f, const numint::array<double,N> &a,
              const numint::array<double,N> &b, T &result, unsigned &neval, CubaReport<T> *report = nullptr) {
  if (options.max_eval <= 0)
    throw std::invalid_argument("numint::cube: the Cuba methods need max_eval > 0");
  const CubaOptions &c = options.cuba;
  const char *statefile = c.statefile.empty() ? nullptr : c.statefile.c_str();
  T err, prob;
  FN_EVAL(f, a, err);  // gives the vectors their size, the Cuba wrappers fill them
  prob = err;
  int nregions = 0, n = 0, fail = 0;
  switch (options.method) {
    case IntegrationMethod::Cuhre:
      cuhre(f, a, b, 1, options.epsrel, options.epsabs, c.flags, options.min_eval, options.max_eval, c.key, statefile,
            nregions, n, fail, result, err, prob);
      break;
    case IntegrationMethod::Vegas:
      vegas(f, a, b, 1, options.epsrel, options.epsabs, c.flags, c.seed, options.min_eval, options.max_eval, c.nstart,
            c.nincrease, c.nbatch, c.gridno, statefile, n, fail, result, err, prob);
      break;
    case IntegrationMethod::Suave:
      suave(f, a, b, 1, options.epsrel, options.epsabs, c.flags, c.seed, options.min_eval, options.max_eval, c.nnew,
            c.nmin, c.flatness, statefile, nregions, n, fail, result, err, prob);
      break;
    case IntegrationMethod::Divonne:
      divonne(f, a, b, 1, options.epsrel, options.epsabs, c.flags, c.seed, options.min_eval, options.max_eval, c.key1,
              c.key2, c.key3, c.maxpass, c.border, c.maxchisq, c.mindeviation, 0, static_cast<int>(N), nullptr, 0,
              nullptr, statefile, nregions, n, fail, result, err, prob);
      break;
    default:
      throw std::invalid_argument("numint::cube_cuba: not a Cuba method");
  }
  neval += n;
  if (report) {
    report->error = err;
    report->prob = prob;
    report->nregions = nregions;
  }
  return fail;
}

/*! Integrates \p f over the box [a,b] with the method of \p options: numint::cube_romb for
 * IntegrationMethod::Romberg (epsabs, epsrel), numint::cube_adaptive for IntegrationMethod::Adaptive (epsabs,
 * epsrel, min_eval, max_eval), and for the Cuba methods (IntegrationMethod::Cuhre, Vegas, Suave, Divonne) cube_cuba().
 * The routines are called with exactly these arguments, so the result is the same as from calling them directly.
 * \p dirty and \p compare are not used by the Cuba methods. This form is for functions with a vector result (vector_d or
 * vector_z), for which the routines have the arguments \p dirty and \p compare; the form for double and dcomplex results
 * is below.
 * \param options method and precisions
 * \param f the functor to integrate
 * \param a lower limits
 * \param b upper limits
 * \param result the integral value
 * \param neval value incremented with the total number of function evaluations
 * \param dirty check convergence on the first dirty values
 * \param compare use another function to determine convergence
 * \param report if not null, filled with the error estimate of the method (and Cuba's `prob` and number of regions), see
 * IntegrationReport
 * \return the return value of the routine that was called
 * \throw std::invalid_argument for a method that is not in IntegrationMethod
 */
template <typename T, unsigned N,
          typename = std::enable_if_t<std::is_same_v<T, vector_d> || std::is_same_v<T, vector_z>>>
int cube(const IntegrationOptions &options, const mdfunction<T,N> &f, const numint::array<double,N> &a,
         const numint::array<double,N> &b, T &result, unsigned &neval, int dirty,
         typename Convergence<T>::type compare = NULL, IntegrationReport<T> *report = nullptr) {
  T *error = report ? &report->error : nullptr;
  if (report) { report->prob = T{}; report->nregions = 0; }
  switch (options.method) {
    case IntegrationMethod::Romberg:
      return cube_romb(f, a, b, options.epsabs, options.epsrel, result, neval, dirty, compare, error);
    case IntegrationMethod::Adaptive:
      return cube_adaptive(f, a, b, options.epsabs, options.epsrel, options.min_eval, options.max_eval, result, neval,
                           dirty, compare, error);
    case IntegrationMethod::Cuhre:
    case IntegrationMethod::Vegas:
    case IntegrationMethod::Suave:
    case IntegrationMethod::Divonne:
      return cube_cuba(options, f, a, b, result, neval, report);
  }
  throw std::invalid_argument("numint::cube: unknown integration method");
}

/*! As the form above, for functions with a double or dcomplex result: numint::cube_romb has no arguments \p dirty and
 * \p compare for these, and numint::cube_adaptive is called with dirty = 0 and the default \p compare.
 */
template <typename T, unsigned N,
          typename = std::enable_if_t<std::is_same_v<T, double> || std::is_same_v<T, dcomplex>>>
int cube(const IntegrationOptions &options, const mdfunction<T,N> &f, const numint::array<double,N> &a,
         const numint::array<double,N> &b, T &result, unsigned &neval, IntegrationReport<T> *report = nullptr) {
  T *error = report ? &report->error : nullptr;
  if (report) { report->prob = T{}; report->nregions = 0; }
  switch (options.method) {
    case IntegrationMethod::Romberg:
      return cube_romb(f, a, b, options.epsabs, options.epsrel, result, neval, error);
    case IntegrationMethod::Adaptive:
      return cube_adaptive(f, a, b, options.epsabs, options.epsrel, options.min_eval, options.max_eval, result, neval, 0,
                           nullptr, error);
    case IntegrationMethod::Cuhre:
    case IntegrationMethod::Vegas:
    case IntegrationMethod::Suave:
    case IntegrationMethod::Divonne:
      return cube_cuba(options, f, a, b, result, neval, report);
  }
  throw std::invalid_argument("numint::cube: unknown integration method");
}

/*! numint::cube for a callable instead of an mdfunction: `numint::cube(options, [&](const auto &x, double &ret) {...}, a, b,
 * result, neval)`. T and N come from \p result, \p a and \p b; the callable is `fn(x, ret)` as in make_mdfunction(). The
 * result is the same as from the form with an mdfunction (the callable is wrapped and passed on). \p dirty and \p compare
 * only exist for vector results, as there; \p report as in the other forms.
 */
template <typename Fn, typename T, unsigned N,
          typename = std::enable_if_t<!std::is_same_v<std::decay_t<Fn>, mdfunction<T,N>> &&
                                      std::is_invocable_v<Fn &, const numint::array<double,N> &, T &>>>
int cube(const IntegrationOptions &options, Fn &&fn, const numint::array<double,N> &a, const numint::array<double,N> &b,
         T &result, unsigned &neval, IntegrationReport<T> *report = nullptr) {
  auto &callable = fn;
  return cube(options, make_mdfunction<T,N>(callable), a, b, result, neval, report);
}

/*! As the form above, for functions with a vector result (see the forms with an mdfunction) */
template <typename Fn, typename T, unsigned N,
          typename = std::enable_if_t<!std::is_same_v<std::decay_t<Fn>, mdfunction<T,N>> &&
                                      std::is_invocable_v<Fn &, const numint::array<double,N> &, T &>>>
int cube(const IntegrationOptions &options, Fn &&fn, const numint::array<double,N> &a, const numint::array<double,N> &b,
         T &result, unsigned &neval, int dirty, typename Convergence<T>::type compare = NULL,
         IntegrationReport<T> *report = nullptr) {
  auto &callable = fn;
  return cube(options, make_mdfunction<T,N>(callable), a, b, result, neval, dirty, compare, report);
}

CLOSE_NUMINT_NAMESPACE

#endif
