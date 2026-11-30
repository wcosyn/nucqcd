// Regression: the resonance model for inclusive deuteron DIS (DIS/InclusiveCrossRes), see progs/incldis/increstest.cpp.
// The FSI integral uses a coarse grid here (setFsiGrid) to keep the test fast, so the values are not converged (the
// default grid is, to 3e-4); they pin the code, not the physics. The convergence is in the ROADMAP.
#include <test_support.hpp>

#include <DIS/InclusiveCrossRes.hpp>
#include <DIS/Resonance.hpp>
#include <Tools/Kinematics/ElectronKinematics.hpp>

#include <cmath>
#include <memory>
#include <sstream>
#include <string>
using namespace nucqcd;

namespace {
nucqcd_test::RefStore refs("reg_inclusive_res");

struct FsiResult {
  double pw, fsi1, fsi2;
};

// proton, x = 0.3, Q^2 = 5 GeV^2, resonances at 1.4 and 2.4 GeV with coefficients +-1/sqrt(2) (as increstest)
FsiResult run(int proton, int symm, int offshell, bool fixprop, int kin_choice, double sigma_slope) {
  std::unique_ptr<ElectronKinematics> elec(ElectronKinematics::CreateWithBeamEnergy(5000.));
  InclusiveCrossRes dinc(proton, "SLAC", "paris", *elec, symm, offshell, fixprop, kin_choice);
  Resonance r1(1.4E03, 1. / std::sqrt(2.), 40., sigma_slope);
  Resonance r2(2.4E03, -1. / std::sqrt(2.), 40., sigma_slope);
  dinc.addResonance(r1);
  dinc.addResonance(r2);
  dinc.setFsiGrid(8, 4, 8, 4);
  FsiResult r{};
  const double Q2 = 5.E06, x = 0.3;
  r.pw = dinc.calc_F2Dinc(Q2, x);
  dinc.calc_F2DincFSI(r.fsi1, r.fsi2, Q2, x);
  return r;
}
}  // namespace

TEST_CASE("InclusiveCrossRes: plane wave", "[inclusive-res]") {
  for (int proton = 0; proton <= 1; proton++) {
    std::unique_ptr<ElectronKinematics> elec(ElectronKinematics::CreateWithBeamEnergy(5000.));
    InclusiveCrossRes dinc(proton, "SLAC", "paris", *elec, 0, 3, true, 0);
    for (double x : {0.3, 0.6}) {
      std::ostringstream key;
      key << (proton ? "p" : "n") << "_x" << x << "_pw";
      const double pw = dinc.calc_F2Dinc(5.E06, x);
      CHECK(pw > 0.);
      CHECK_REF(refs, key.str(), pw, 1e-6);
    }
  }
}

TEST_CASE("InclusiveCrossRes: FSI, coarse grid", "[inclusive-res]") {
  struct Config {
    const char *name;
    int symm, offshell;
    bool fixprop;
    int kin_choice;
    double slope;
  };
  // fixed propagator masses with the mass difference term (symm 0, 3: no off-shell amplitude), the dipole and the beta
  // off-shell amplitudes, the kinematic cut (kin_choice 1), and a nonzero slope of sigma(Q^2)
  const Config configs[] = {{"fix_symm0_off3", 0, 3, true, 0, 0.},
                            {"fix_symm0_off2_cut", 0, 2, true, 1, 0.},
                            {"fix_symmm1_off1_cut", -1, 1, true, 1, 0.},
                            {"nofix_symm0_off3_slope", 0, 3, false, 0, 1.}};
  for (const Config &c : configs) {
    const FsiResult r = run(1, c.symm, c.offshell, c.fixprop, c.kin_choice, c.slope);
    CHECK_REF(refs, std::string("p_") + c.name + "_fsi1", r.fsi1, 1e-6, 1e-12);
    CHECK_REF(refs, std::string("p_") + c.name + "_fsi2", r.fsi2, 1e-6, 1e-12);
  }
}

TEST_CASE("InclusiveCrossRes: the FSI cancels exactly when the resonances only enter through the coefficients", "[inclusive-res]") {
  // symm 1, fixed masses off, slope 0: both resonances give the same amplitude, the pair integrals have the signs
  // + - - + (coefficients +-1/sqrt(2)) and sum to zero (ROADMAP, step 4, InclusiveCrossRes)
  for (int proton = 0; proton <= 1; proton++) {
    const FsiResult r = run(proton, 1, 3, false, 0, 0.);
    CHECK(std::abs(r.fsi1) < 1e-9 * r.pw);
    CHECK(std::abs(r.fsi2) < 1e-9 * r.pw);
  }
  // with fixed masses, symm 0 it does not cancel: a few percent of the plane wave
  const FsiResult r = run(1, 0, 3, true, 0, 0.);
  CHECK(r.fsi1 / r.pw > 0.02);
  CHECK(r.fsi1 / r.pw < 0.1);
}
