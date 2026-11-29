// Cuba integrators through the numint wrappers (Integrator/numint/numint2Cuba.hpp).
// The main() of the tests sets CUBACORES=0 (serial), so runs with a fixed seed are reproducible.
#include <test_support.hpp>

#include <catch2/generators/catch_generators.hpp>

#include <Integrator/numint/cube.hpp>
#include <Integrator/numint/numint.hpp>

#include <cmath>
#include <filesystem>

using Catch::Matchers::WithinAbs;
using Catch::Matchers::WithinRel;

namespace {
const double pi = std::acos(-1.);
// smooth 4D Gaussian on [-1,1]^4: exact (sqrt(pi) erf(1))^4
void gauss4(const numint::array<double, 4> &x, void *, double &ret) {
  ret = std::exp(-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2] + x[3] * x[3]));
}
const double gauss4_exact = std::pow(std::sqrt(pi) * std::erf(1.), 4);
// indicator of the 4D unit ball on [-1,1]^4: exact pi^2/2
void ball4(const numint::array<double, 4> &x, void *, double &ret) {
  ret = (x[0] * x[0] + x[1] * x[1] + x[2] * x[2] + x[3] * x[3] <= 1.) ? 1. : 0.;
}
const numint::array<double, 4> lower = {{-1., -1., -1., -1.}};
const numint::array<double, 4> upper = {{1., 1., 1., 1.}};

double run_vegas(numint::mdfunction<double, 4> &f, double &err) {
  int neval = 0, fail = 0;
  double result = 0., prob = 0.;
  numint::vegas(f, lower, upper, 1, 1e-3, 1e-12, 0, 9875661, 10000, 400000, 1000, 10000, 20000, 0, nullptr,
                neval, fail, result, err, prob);
  return result;
}
}  // namespace

TEST_CASE("Cuhre on a smooth 4D Gaussian", "[cuba]") {
  numint::mdfunction<double, 4> f;
  f.func = &gauss4;
  int nregions = 0, neval = 0, fail = 0;
  double result = 0., err = 0., prob = 0.;
  numint::cuhre(f, lower, upper, 1, 1e-8, 1e-12, 0, 1000, 1000000, 9, nullptr, nregions, neval, fail, result, err,
                prob);
  CHECK(fail == 0);
  CHECK_THAT(result, WithinRel(gauss4_exact, 1e-7));
}

TEST_CASE("Vegas on a smooth 4D Gaussian, reproducible with fixed seed", "[cuba]") {
  numint::mdfunction<double, 4> f;
  f.func = &gauss4;
  double err1 = 0., err2 = 0.;
  const double r1 = run_vegas(f, err1);
  const double r2 = run_vegas(f, err2);
  CHECK_THAT(r1, WithinAbs(gauss4_exact, 5. * err1));
  CHECK_THAT(r1, WithinRel(gauss4_exact, 5e-3));
  CHECK(r1 == r2);  // same seed, serial: bit-identical
}

TEST_CASE("Suave on the 4D unit ball (discontinuous integrand)", "[cuba]") {
  numint::mdfunction<double, 4> f;
  f.func = &ball4;
  int nregions = 0, neval = 0, fail = 0;
  double result = 0., err = 0., prob = 0.;
  numint::suave(f, lower, upper, 1, 1e-3, 1e-12, 0, 6667, 10000, 1000000, 5000, 2, 25., nullptr, nregions, neval,
                fail, result, err, prob);
  CHECK_THAT(result, WithinRel(pi * pi / 2., 1e-2));
}

TEST_CASE("Divonne on the 4D unit ball (discontinuous integrand)", "[cuba]") {
  numint::mdfunction<double, 4> f;
  f.func = &ball4;
  int nregions = 0, neval = 0, fail = 0;
  double result = 0., err = 0., prob = 0.;
  numint::divonne(f, lower, upper, 1, 1e-3, 1e-12, 0, 1235488, 10000, 1000000, 47, 1, 1, 5, 0., 10., 0.25, 0, 4,
                  nullptr, 0, nullptr, nullptr, nregions, neval, fail, result, err, prob);
  CHECK_THAT(result, WithinRel(pi * pi / 2., 1e-2));
}

// Suave used to crash ("buffer overflow detected") for flatness < 1 and return wrong values with
// fail = 1 for flatness 1..5: Cuba 4.2.1 capped the accumulated fluctuation with Max instead of Min
// (src/suave/Fluct.c), so it overflowed. Patched in the bundled Cuba.
TEST_CASE("Suave on a smooth 4D Gaussian for small and large flatness", "[cuba]") {
  numint::mdfunction<double, 4> f;
  f.func = &gauss4;
  const double flatness = GENERATE(0.25, 2., 25.);
  CAPTURE(flatness);
  int nregions = 0, neval = 0, fail = 0;
  double result = 0., err = 0., prob = 0.;
  numint::suave(f, lower, upper, 1, 1e-3, 1e-12, 0, 6667, 10000, 1000000, 5000, 2, flatness, nullptr, nregions, neval,
                fail, result, err, prob);
  CHECK(fail == 0);
  CHECK_THAT(result, WithinRel(gauss4_exact, 1e-2));
}

// ---- the Cuba methods through numint::cube -------------------------------------------------------------------------
namespace {
void gauss4_z(const numint::array<double, 4> &x, void *, numint::dcomplex &ret) {
  double g;
  gauss4(x, nullptr, g);
  ret = numint::dcomplex(g, 2. * g);
}
void gauss4_v(const numint::array<double, 4> &x, void *, numint::vector_d &ret) {
  double g;
  gauss4(x, nullptr, g);
  ret = numint::vector_d{g, -g};
}
numint::IntegrationOptions cuba_options(numint::IntegrationMethod method) {
  numint::IntegrationOptions o{method, 1e-12, 1e-3, 10000, 1000000};
  o.cuba.seed = 1234;  // Vegas, Suave, Divonne
  o.cuba.key = 9;      // Cuhre in 4D
  return o;
}
}  // namespace

TEST_CASE("numint::cube: Cuhre gives the direct call of numint::cuhre", "[cuba]") {
  numint::mdfunction<double, 4> f;
  f.func = &gauss4;
  numint::IntegrationOptions o{numint::IntegrationMethod::Cuhre, 1e-12, 1e-8, 1000, 1000000};
  o.cuba.key = 9;
  double viacube = 0.;
  unsigned neval = 0;
  CHECK(numint::cube(o, f, lower, upper, viacube, neval) == 0);
  int nregions = 0, n = 0, fail = 0;
  double direct = 0., err = 0., prob = 0.;
  numint::cuhre(f, lower, upper, 1, 1e-8, 1e-12, 0, 1000, 1000000, 9, nullptr, nregions, n, fail, direct, err, prob);
  CHECK(viacube == direct);
  CHECK(neval == static_cast<unsigned>(n));
  CHECK_THAT(viacube, WithinRel(gauss4_exact, 1e-7));
}

TEST_CASE("numint::cube: the four Cuba methods integrate a smooth 4D Gaussian", "[cuba]") {
  numint::mdfunction<double, 4> f;
  f.func = &gauss4;
  const auto method = GENERATE(numint::IntegrationMethod::Cuhre, numint::IntegrationMethod::Vegas,
                               numint::IntegrationMethod::Suave, numint::IntegrationMethod::Divonne);
  double result = 0.;
  unsigned neval = 0;
  numint::CubaReport<double> report;
  CHECK(numint::cube_cuba(cuba_options(method), f, lower, upper, result, neval, &report) == 0);
  CHECK_THAT(result, WithinRel(gauss4_exact, 5e-3));
  CHECK(neval > 0);
  CHECK(report.error > 0.);
  CHECK(report.error < 5e-3 * result);
}

TEST_CASE("numint::cube: Cuba methods with complex and vector results", "[cuba]") {
  numint::mdfunction<numint::dcomplex, 4> fz;
  fz.func = &gauss4_z;
  numint::mdfunction<numint::vector_d, 4> fv;
  fv.func = &gauss4_v;
  const auto method = GENERATE(numint::IntegrationMethod::Cuhre, numint::IntegrationMethod::Suave);
  numint::dcomplex z;
  numint::vector_d v;
  unsigned neval = 0;
  numint::cube(cuba_options(method), fz, lower, upper, z, neval);
  CHECK_THAT(z.real(), WithinRel(gauss4_exact, 5e-3));
  CHECK_THAT(z.imag(), WithinRel(2. * gauss4_exact, 5e-3));
  numint::cube(cuba_options(method), fv, lower, upper, v, neval, 0);
  REQUIRE(v.size() == 2);
  CHECK_THAT(v[0], WithinRel(gauss4_exact, 5e-3));
  CHECK_THAT(v[1], WithinRel(-gauss4_exact, 5e-3));
}

TEST_CASE("numint::cube: Cuba methods need max_eval > 0", "[cuba]") {
  numint::mdfunction<double, 4> f;
  f.func = &gauss4;
  auto o = cuba_options(numint::IntegrationMethod::Cuhre);
  o.max_eval = 0;
  double result = 0.;
  unsigned neval = 0;
  CHECK_THROWS_AS(numint::cube(o, f, lower, upper, result, neval), std::invalid_argument);
}

// ---- numint::cube with a callable (lambda) --------------------------------------------------------------------------
TEST_CASE("numint::cube with a lambda gives the same as with an mdfunction", "[numint]") {
  numint::mdfunction<double, 4> f;
  f.func = &gauss4;
  const auto method = GENERATE(numint::IntegrationMethod::Romberg, numint::IntegrationMethod::Adaptive,
                               numint::IntegrationMethod::Cuhre);
  numint::IntegrationOptions o{method, 1e-12, 1e-5, 1000, 100000};
  o.cuba.key = 9;
  double a = 0., b = 0.;
  unsigned na = 0, nb = 0;
  numint::cube(o, f, lower, upper, a, na);
  numint::cube(o, [](const numint::array<double, 4> &x, double &ret) { gauss4(x, nullptr, ret); }, lower, upper, b, nb);
  CHECK(a == b);
  CHECK(na == nb);
}

TEST_CASE("numint::cube with a capturing lambda, complex and vector results", "[numint]") {
  const double scale = 3.;  // captured
  numint::IntegrationOptions o{numint::IntegrationMethod::Adaptive, 1e-12, 1e-6, 1000, 1000000};
  numint::dcomplex z;
  unsigned neval = 0;
  numint::cube(o, [&](const numint::array<double, 4> &x, numint::dcomplex &ret) {
    double g;
    gauss4(x, nullptr, g);
    ret = numint::dcomplex(scale * g, -g);
  }, lower, upper, z, neval);
  CHECK_THAT(z.real(), WithinRel(scale * gauss4_exact, 1e-5));
  CHECK_THAT(z.imag(), WithinRel(-gauss4_exact, 1e-5));
  numint::vector_d v;
  numint::cube(o, [&](const numint::array<double, 4> &x, numint::vector_d &ret) {
    double g;
    gauss4(x, nullptr, g);
    ret = numint::vector_d{g, scale * g};
  }, lower, upper, v, neval, 0);
  REQUIRE(v.size() == 2);
  CHECK_THAT(v[1], WithinRel(scale * gauss4_exact, 1e-5));
}

TEST_CASE("numint::cube: Cuba methods with a state file give the same as without", "[cuba]") {
  numint::mdfunction<double, 4> f;
  f.func = &gauss4;
  auto o = cuba_options(numint::IntegrationMethod::Cuhre);
  double plain = 0., withfile = 0.;
  unsigned n1 = 0, n2 = 0;
  numint::cube(o, f, lower, upper, plain, n1);
  o.cuba.statefile = (std::filesystem::temp_directory_path() / "nucqcd_unit_cuba_state").string();
  numint::cube(o, f, lower, upper, withfile, n2);
  CHECK(plain == withfile);
  CHECK(n1 == n2);
  std::filesystem::remove(o.cuba.statefile);
}

// ---- the flux integrator of the sdiff programs: numint::cube with flux_integrator_options gives the direct calls of the old code ----
#include <progs/neutrinoQE/flux_integrator.hpp>

namespace {
void gauss3_v(const numint::array<double, 3> &x, void *, numint::vector_d &ret) {
  const double g = std::exp(-(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]));
  ret = numint::vector_d{g, 2. * g};
}
}  // namespace

TEST_CASE("sdiff flux integrator: numint::cube equals the direct calls of the old code", "[cuba]") {
  numint::mdfunction<numint::vector_d, 3> f;
  f.func = &gauss3_v;
  const numint::array<double, 3> lo = {{-1., -1., -1.}}, hi = {{1., 1., 1.}};
  const std::string tmp = (std::filesystem::temp_directory_path() / "nucqcd_unit_flux").string();
  const int flux = GENERATE(0, 1, 2, 3, 4);
  // old direct calls (parameters of sdiff_Q2 until 2026-11); the state files are separate for the two calls
  numint::vector_d direct(2, 0.), err(2, 0.), prob(2, 0.);
  unsigned count = 0;
  int nregions = 0, countt = 0, fail = 0;
  const int nvec = 1, flags = 2, seed = 235, minEval = 100, maxEvalcuba = 20000;
  const double epsrel = 1.E-01, epsabs = 1.E-25;
  const std::string stf_old = tmp + "_old", stf_new = tmp + "_new";
  if (flux == 0) numint::vegas(f, lo, hi, nvec, epsrel, epsabs, flags, seed, minEval, maxEvalcuba, 1000, 500, 1000, 0, (stf_old + "vegas").c_str(), countt, fail, direct, err, prob);
  if (flux == 1) numint::cuhre(f, lo, hi, nvec, epsrel, epsabs, flags, minEval, maxEvalcuba, 11, (stf_old + "cuhre").c_str(), nregions, countt, fail, direct, err, prob);
  if (flux == 2) numint::cube_romb(f, lo, hi, 1.E-25, 1.E-01, direct, count, 0);
  if (flux == 3) numint::cube_adaptive(f, lo, hi, 1.E-25, 1.E-03, 2E02, 2E04, direct, count, 0);
  if (flux == 4) numint::divonne(f, lo, hi, nvec, epsrel, epsabs, flags, seed, minEval, maxEvalcuba, 7, 7, 0, 5, 0, 10, 0.25, 0, 3, NULL, 0, 0, (stf_old + "divonne").c_str(), nregions, countt, fail, direct, err, prob);
  numint::vector_d viacube(2, 0.);
  unsigned neval = 0;
  numint::cube(flux_integrator_options(flux, stf_new), f, lo, hi, viacube, neval, 0);
  CHECK(viacube[0] == direct[0]);
  CHECK(viacube[1] == direct[1]);
  const bool cuba = flux == 0 || flux == 1 || flux == 4;
  CHECK(neval == static_cast<unsigned>(cuba ? countt : count));
  for (const char *m : {"vegas", "cuhre", "divonne"}) {
    std::filesystem::remove(stf_old + m);
    std::filesystem::remove(stf_new + m);
  }
  CHECK_THROWS_AS(flux_integrator_options(5, "x"), std::invalid_argument);
}

// SCX_test and 2bodymom: complex results through cube_cuba, with the error estimate of the report, as the direct calls of the old code
TEST_CASE("numint::cube_cuba equals the direct Suave and Cuhre calls of 2bodymom (complex result, error estimate)", "[cuba]") {
  numint::mdfunction<numint::dcomplex, 4> f;
  f.func = &gauss4_z;
  using C = numint::dcomplex;
  {  // Suave as in SCX_test.cpp
    C direct, err, prob;
    int nregions = 0, neval = 0, fail = 0;
    numint::suave(f, lower, upper, 1, 1e-4, 1e-8, 0x00, 113337, 1000, 100000, 5000, 2, 0.2, NULL, nregions, neval, fail, direct, err, prob);
    numint::IntegrationOptions o{numint::IntegrationMethod::Suave, 1e-8, 1e-4, 1000, 100000};
    o.cuba.seed = 113337;
    o.cuba.nnew = 5000;
    o.cuba.nmin = 2;
    o.cuba.flatness = 0.2;
    C viacube;
    numint::CubaReport<C> report;
    unsigned n = 0;
    numint::cube_cuba(o, f, lower, upper, viacube, n, &report);
    CHECK(viacube == direct);
    CHECK(report.error == err);
    CHECK(report.prob == prob);
    CHECK(report.nregions == nregions);
    CHECK(n == static_cast<unsigned>(neval));
  }
  {  // Cuhre as in 2bodymom.cpp
    C direct, err, prob;
    int nregions = 0, neval = 0, fail = 0;
    numint::cuhre(f, lower, upper, 1, 1e-4, 1e-8, 0x00, 1000, 100000, 9, NULL, nregions, neval, fail, direct, err, prob);
    numint::IntegrationOptions o{numint::IntegrationMethod::Cuhre, 1e-8, 1e-4, 1000, 100000};
    o.cuba.key = 9;  // 2bodymom: 11 in 3D, here the 4D integrand needs 9
    C viacube;
    numint::CubaReport<C> report;
    unsigned n = 0;
    numint::cube_cuba(o, f, lower, upper, viacube, n, &report);
    CHECK(viacube == direct);
    CHECK(report.error == err);
    CHECK(n == static_cast<unsigned>(neval));
  }
}

// ---- the error estimate of numint::cube (IntegrationReport) -------------------------------------------------------
namespace {
numint::IntegrationOptions report_options(numint::IntegrationMethod method) {
  numint::IntegrationOptions o{method, 1e-12, 1e-6, 1000, 1000000};
  o.cuba.seed = 1234;
  o.cuba.key = 9;
  return o;
}
}  // namespace

TEST_CASE("numint::cube: the report does not change the result and holds a sensible error estimate", "[numint]") {
  numint::mdfunction<double, 4> f;
  f.func = &gauss4;
  const auto method = GENERATE(numint::IntegrationMethod::Romberg, numint::IntegrationMethod::Adaptive,
                               numint::IntegrationMethod::Cuhre, numint::IntegrationMethod::Vegas,
                               numint::IntegrationMethod::Suave, numint::IntegrationMethod::Divonne);
  const auto o = report_options(method);
  double plain = 0., withreport = 0.;
  unsigned n1 = 0, n2 = 0;
  numint::IntegrationReport<double> report;
  report.error = -1.;  // must be overwritten
  numint::cube(o, f, lower, upper, plain, n1);
  numint::cube(o, f, lower, upper, withreport, n2, &report);
  CHECK(plain == withreport);
  CHECK(n1 == n2);
  CHECK(report.error >= 0.);
  CHECK(report.error < 1e-2 * withreport);
  const bool cuba = method == numint::IntegrationMethod::Cuhre || method == numint::IntegrationMethod::Vegas ||
                    method == numint::IntegrationMethod::Suave || method == numint::IntegrationMethod::Divonne;
  if (!cuba) {
    CHECK(report.prob == 0.);
    CHECK(report.nregions == 0);
  }
  // the deterministic methods: the true error is below the estimate (the estimates are conservative on this smooth integrand)
  if (method == numint::IntegrationMethod::Romberg || method == numint::IntegrationMethod::Adaptive ||
      method == numint::IntegrationMethod::Cuhre)
    CHECK(std::abs(withreport - gauss4_exact) <= report.error + 1e-14);
  else
    CHECK(std::abs(withreport - gauss4_exact) <= 10. * report.error + 1e-3 * gauss4_exact);  // Monte Carlo: statistical
}

TEST_CASE("numint::cube: the error estimate for complex and vector results", "[numint]") {
  numint::mdfunction<numint::dcomplex, 4> fz;
  fz.func = &gauss4_z;
  numint::mdfunction<numint::vector_d, 4> fv;
  fv.func = &gauss4_v;
  const auto method = GENERATE(numint::IntegrationMethod::Romberg, numint::IntegrationMethod::Adaptive,
                               numint::IntegrationMethod::Cuhre);
  const auto o = report_options(method);
  numint::dcomplex z, zr;
  numint::IntegrationReport<numint::dcomplex> rz;
  unsigned n = 0;
  numint::cube(o, fz, lower, upper, z, n);
  numint::cube(o, fz, lower, upper, zr, n, &rz);
  CHECK(z == zr);
  CHECK(rz.error.real() >= 0.);
  CHECK(rz.error.imag() >= 0.);
  CHECK(std::abs(zr.real() - gauss4_exact) <= rz.error.real() + 1e-14);
  CHECK(std::abs(zr.imag() - 2. * gauss4_exact) <= rz.error.imag() + 1e-14);
  numint::vector_d v, vr;
  numint::IntegrationReport<numint::vector_d> rv;
  numint::cube(o, fv, lower, upper, v, n, 0);
  numint::cube(o, fv, lower, upper, vr, n, 0, NULL, &rv);
  CHECK(v == vr);
  REQUIRE(rv.error.size() == 2);
  CHECK(std::abs(vr[0] - gauss4_exact) <= rv.error[0] + 1e-14);
  CHECK(std::abs(vr[1] + gauss4_exact) <= rv.error[1] + 1e-14);
}

TEST_CASE("numint::cube: the error estimate through a callable", "[numint]") {
  numint::IntegrationOptions o{numint::IntegrationMethod::Adaptive, 1e-12, 1e-6, 1000, 1000000};
  double r = 0.;
  unsigned n = 0;
  numint::IntegrationReport<double> report;
  numint::cube(o, [](const numint::array<double, 4> &x, double &ret) { gauss4(x, nullptr, ret); }, lower, upper, r, n, &report);
  CHECK(report.error > 0.);
  CHECK(std::abs(r - gauss4_exact) <= report.error);
}
