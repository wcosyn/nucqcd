// Regression [slow]: the Glauber grid points computed by several processes (GlauberThickGridCommon::setProcesses, run_forked) are
// the same numbers as with one process: the processes compute the same points with the same code, so the grids agree to the last bit.
#include <test_support.hpp>

#include <Glauber/FastParticle.hpp>
#include <Glauber/GlauberDecayGridThick.hpp>
#include <Glauber/GlauberGridThick.hpp>
#include <Glauber/MeanFieldNucleusThick.hpp>

#include <catch2/catch_test_macros.hpp>
#include <cstdlib>
#include <complex>
#include <filesystem>
#include <string>
#include <vector>
using namespace nucqcd;

namespace {
template <class Grid>
std::vector<std::complex<double> > values(Grid &grid, int ngrids, double R) {
  const double pts[][3] = {{0.0, 0.3, 0.}, {0.1, -0.9, 1.}, {0.3, -0.5, 0.4}, {0.5, 0.2, 0.}, {0.6, 1., 0.}, {0.8, 0.9, 2.5}};
  std::vector<std::complex<double> > v;
  for (const auto &pt : pts)
    for (int g = 0; g < ngrids; g++) v.push_back(grid.getFsiGridN_interp3(g, pt[0] * R, pt[1], pt[2]));
  return v;
}
// every run gets an empty cache directory, so that none reads the grid of another
std::string fresh_cache(const std::string &dir, const std::string &name) {
  const std::filesystem::path cache = std::filesystem::path(dir) / "grid_cache_test" / name;
  std::filesystem::remove_all(cache);
  setenv("NUCQCD_GRID_DIR", cache.c_str(), 1);
  return cache.string();
}
void remove_cache(const std::string &cache) {
  unsetenv("NUCQCD_GRID_DIR");
  std::filesystem::remove_all(cache);
}
}  // namespace

TEST_CASE("Grids computed by several processes equal those of one: GlauberGridThick, proton off axis and along z", "[glauber][parallel]") {
  const std::string dir = nucqcd_test::share_dir();
  MeanFieldNucleusThick carbon(MeanFieldNucleus::C, dir);
  for (double theta : {0.5, 0.}) {
    std::vector<std::complex<double> > v[2];
    for (int run = 0; run < 2; run++) {
      const std::string cache = fresh_cache(dir, "parallel_proton" + std::to_string(run));
      FastParticle proton(0, 0, 1500., theta, 0., 8., 0., 1., 1., dir);
      GlauberGridThick grid(8, 6, 3, &carbon, 1.E-03, IntegrationMethod::Adaptive, dir);
      grid.setProcesses(run == 0 ? 1 : 3);
      grid.addParticle(proton);
      grid.fillGrids();
      v[run] = values(grid, 4, carbon.getRange());
      remove_cache(cache);
    }
    REQUIRE(v[0].size() == v[1].size());
    for (size_t i = 0; i < v[0].size(); i++) CHECK(v[0][i] == v[1][i]);
  }
}

TEST_CASE("Grids computed by several processes equal those of one: GlauberDecayGridThick, rho", "[glauber][parallel]") {
  const std::string dir = nucqcd_test::share_dir();
  MeanFieldNucleusThick carbon(MeanFieldNucleus::C, dir);
  std::vector<std::complex<double> > v[2];
  for (int run = 0; run < 2; run++) {
    const std::string cache = fresh_cache(dir, "parallel_rho" + std::to_string(run));
    FastParticle rho(4, 0, 2000., 0.5, 0., 2., 145., 1., 1., dir);
    GlauberDecayGridThick grid(8, 6, 3, &carbon, 1.E-03, IntegrationMethod::Adaptive, dir);
    grid.setProcesses(run == 0 ? 1 : 4);
    grid.addParticle(rho);
    grid.fillGrids();
    v[run] = values(grid, 8, carbon.getRange());
    remove_cache(cache);
  }
  REQUIRE(v[0].size() == v[1].size());
  for (size_t i = 0; i < v[0].size(); i++) CHECK(v[0][i] == v[1][i]);
}
