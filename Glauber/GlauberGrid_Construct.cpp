/*
 * GlauberGrid_Construct.cpp
 * GlauberGrid: computing the grids
 * (constructAllGrids, constructCtGrid, the Glauber phases of one grid point and the integrands).
 * Part of the implementation of GlauberGrid, split from GlauberGrid.cpp in 2026-11 (the functions were moved verbatim).
 */

#include <cstdlib>
#include <Integrator/numint/cube.hpp>
#include <Tools/Core/ErrorMessage.hpp>
#include <Tools/Core/ForkPool.hpp>
#include <iostream>
#include <fstream>
#include <complex>
#include <cassert>

using namespace std;

#include <Glauber/GlauberGrid.hpp>
#include <Tools/Core/Utilfunctions.hpp>
#include <Tools/Core/AuxFunction.hpp>

namespace nucqcd {


//calc both fsi and fsi+ct grid
void GlauberGrid::constructAllGrids() { constructGrids(false); }

//calc only ct grid
void GlauberGrid::constructCtGrid() { constructGrids(true); }

void GlauberGrid::setHitPoint(const int i, const int j, const int k) {
  r_hit = float (i) * getPnucleus()->getRange() / getRgrid();
  costheta_hit = -2. * j / getCthgrid() + 1.;
  sintheta_hit = sqrt(1. - costheta_hit * costheta_hit);
  phi_hit = (getAllinplane()? 1. : 2.) * PI * k / getPhigrid();
  if (std::isnan(phi_hit))
    phi_hit = 0.;
  sincos(phi_hit, &sinphi_hit, &cosphi_hit);
  for (size_t it = 0; it < getParticles().size(); it++) {
    getParticles()[it].setHitcoord(r_hit, costheta_hit, sintheta_hit, cosphi_hit, sinphi_hit);
  }
}

//the last "shell" of the arrays holds the product of the factors of all nucleons: protons, then neutrons, each shell to the power 2
//(the m and -m states) except the last one when it holds only one nucleon
void GlauberGrid::productOfShells(const bool ctOnly, const int i, const int j, const int k) {
  const int total = getPnucleus()->getTotalLevels();
  for (int pass = ctOnly ? 1 : 0; pass < 2; pass++) {
    auto &a = (pass == 0 ? fsi_grid : fsi_ct_grid);
    a[total][0][i][j][k] = 1.;
    for (int s = 0; s < getPnucleus()->getPLevels() - 1; s++) {
      for (int mm = 0; mm < ((getPnucleus()->getJ_array()[s] + 1) / 2); mm++) {
        a[total][0][i][j][k] *= pow(a[s][mm][i][j][k], 2.);
      }
    }
    //special care for last shell if it's not full
    //finalmproton was determined earlier!
    for (int mm = 0; mm < getPnucleus()->getFinalMProton(); mm++) {
      a[total][0][i][j][k] *= pow(a[getPnucleus()->getPLevels() - 1][mm][i][j][k], 2.);
    }
    //odd # of protons in last shell
    if (getPnucleus()->getOnlyOneProton()) {
      a[total][0][i][j][k] *= a[getPnucleus()->getPLevels() - 1][getPnucleus()->getFinalMProton()][i][j][k];
    }
    //pair # of protons in last shell
    else {
      a[total][0][i][j][k] *= pow(a[getPnucleus()->getPLevels() - 1][getPnucleus()->getFinalMProton()][i][j][k], 2.);
    }
    //multiply all neutron phases except last shell
    for (int s = getPnucleus()->getPLevels(); s < (total - 1); s++) {
      for (int mm = 0; mm < ((getPnucleus()->getJ_array()[s] + 1) / 2); mm++) {
        a[total][0][i][j][k] *= pow(a[s][mm][i][j][k], 2.);
      }
    }
    //special care for last shell if it's not full
    //getPnucleus()->getFinalMNeutron was determined earlier!
    for (int mm = 0; mm < getPnucleus()->getFinalMNeutron(); mm++) {
      a[total][0][i][j][k] *= pow(a[total - 1][mm][i][j][k], 2.);
    }
    //odd # of neutrons in last shell
    if (getPnucleus()->getOnlyOneNeutron()) {
      a[total][0][i][j][k] *= a[total - 1][getPnucleus()->getFinalMNeutron()][i][j][k];
    }
    //pair # of neutrons in last shell
    else {
      a[total][0][i][j][k] *= pow(a[total - 1][getPnucleus()->getFinalMNeutron()][i][j][k], 2.);
    }
  }
}

//the values of the shells (not the product) at a grid point of the arrays that constructGrids fills, to and from a list of doubles
void GlauberGrid::packPoint(const bool ctOnly, const int i, const int j, const int k, double *out) const {
  for (int pass = ctOnly ? 1 : 0; pass < 2; pass++) {
    const auto &a = (pass == 0 ? fsi_grid : fsi_ct_grid);
    for (int level = 0; level < getPnucleus()->getTotalLevels(); level++) {
      for (int mm = 0; mm < ((getPnucleus()->getJ_array()[level] + 1) / 2); mm++) {
        const complex<double> v = a[level][mm][i][j][k];
        *out++ = v.real();
        *out++ = v.imag();
      }
    }
  }
}

void GlauberGrid::unpackPoint(const bool ctOnly, const int i, const int j, const int k, const double *in) {
  for (int pass = ctOnly ? 1 : 0; pass < 2; pass++) {
    auto &a = (pass == 0 ? fsi_grid : fsi_ct_grid);
    for (int level = 0; level < getPnucleus()->getTotalLevels(); level++) {
      for (int mm = 0; mm < ((getPnucleus()->getJ_array()[level] + 1) / 2); mm++) {
        a[level][mm][i][j][k] = complex<double>(in[0], in[1]);
        in += 2;
      }
    }
  }
}

void GlauberGrid::constructGrids(const bool ctOnly) {
  // The loops over the grid points, one slice of constant r at a time. A point where all factors are one (the threshold)
  // makes the points at larger r with the same angles one too; the point at r = 0 and the points along the z axis are
  // computed for one phi and copied. The points of a slice are independent: up to `processes` processes compute them (run_forked).
  const int total = getPnucleus()->getTotalLevels();
  const int cth = getCthgrid(), nphi = getPhigrid();
  std::vector<std::vector<int> > treshold(cth + 1, std::vector<int>(nphi + 1, 0));
  size_t nvalues = 0;
  for (int level = 0; level < total; level++) nvalues += 2 * size_t((getPnucleus()->getJ_array()[level] + 1) / 2) * (ctOnly ? 1 : 2);

  auto copyPoint = [&](int di, int dj, int dk, int si, int sj, int sk) {
    for (int level = 0; level < total; level++) {
      for (int mm = 0; mm < ((getPnucleus()->getJ_array()[level] + 1) / 2); mm++) {
        if (!ctOnly) fsi_grid[level][mm][di][dj][dk] = fsi_grid[level][mm][si][sj][sk];
        fsi_ct_grid[level][mm][di][dj][dk] = fsi_ct_grid[level][mm][si][sj][sk];
      }
    }
    if (!ctOnly) fsi_grid[total][0][di][dj][dk] = fsi_grid[total][0][si][sj][sk];
    fsi_ct_grid[total][0][di][dj][dk] = fsi_ct_grid[total][0][si][sj][sk];
  };

  for (int i = 0; i <= getRgrid(); i++) {
    std::vector<std::pair<int, int> > tasks, ones;
    if (i == 0) tasks.push_back({0, 0});  // all other points of r = 0 are copies
    else {
      for (int j = 0; j <= cth; j++) {
        const bool pole = (j == 0 || j == cth);
        for (int k = 0; k <= nphi; k++) {
          if (treshold[j][k] == 0) {
            tasks.push_back({j, k});
            if (pole) break;  // the other phi are copies
          }
          else ones.push_back({j, k});
        }
      }
    }
    run_forked(tasks.size(), processes, nvalues,
               [&](size_t t, double *out) {
                 setHitPoint(i, tasks[t].first, tasks[t].second);
                 if (ctOnly) calcGlauberphasesCt(i, tasks[t].first, tasks[t].second);
                 else calcGlauberphasesBoth(i, tasks[t].first, tasks[t].second);
                 packPoint(ctOnly, i, tasks[t].first, tasks[t].second, out);
               },
               [&](size_t t, const double *in) { unpackPoint(ctOnly, i, tasks[t].first, tasks[t].second, in); });

    for (const auto &task : tasks) {
      const int j = task.first, k = task.second;
      productOfShells(ctOnly, i, j, k);
      if (abs(fsi_ct_grid[total][0][i][j][k]) > 0.999999 && (ctOnly || abs(fsi_grid[total][0][i][j][k]) > 0.999999)) {
        treshold[j][k] = 1;
        if (j == 0 || j == cth) {
          for (int ll = 1; ll <= nphi; ll++) treshold[j][ll] = 1;
        }
      }
      if (i == 0) {  //r=0 symmetry shortcut
        for (int jj = 0; jj <= cth; jj++) for (int kk = 0; kk <= nphi; kk++) copyPoint(i, jj, kk, 0, 0, 0);
      }
      else if (j == 0 || j == cth) {  //theta=0 or Pi symmetry shortcut
        for (int kk = 1; kk <= nphi; kk++) copyPoint(i, j, kk, i, j, 0);
      }
    }
    //treshold reached, fill with 1s
    for (const auto &one : ones) {
      for (int s = 0; s < (total + 1); s++) {
        for (int mm = 0; mm < (s == total? 1 : ((getPnucleus()->getJ_array()[s] + 1) / 2)); mm++) {
          if (!ctOnly) fsi_grid[s][mm][i][one.first][one.second] = 1.;
          fsi_ct_grid[s][mm][i][one.first][one.second] = 1.;
        }
      }
    }
  }
}

//calc glauberphases for one gridpoint
void GlauberGrid::calcGlauberphasesBoth(const int i, const int j, const int k) {
  for (int level = 0; level < getPnucleus()->getTotalLevels(); level++) {
    for (int mm = 0; mm < ((getPnucleus()->getJ_array()[level] + 1) / 2); mm++) {
      int res = 90;
      unsigned count = 0;
      double deeserror = 0.;
      if (getParticles().size() == 1 && getParticles()[0].getCosTheta() == 1.) {
        throw std::invalid_argument(nucqcd::ErrorMessage() << "You should be using the OneGlauberGrid class boy!" );
      }
      else if (getParticles().size() == 1 && useTiltedFrame) {
        calcTilted(i, j, k, level, mm, false);
      }
      else {
        numint::array < double, 3 > lower = { {0., -1., 0.} };
        numint::array < double, 3 > upper = { {getPnucleus()->getRange(), 1., 2. * PI} };

        GlauberGrid::Ftor_one F;
        F.grid = this;
        F.level = level;
        F.mm = mm;
        numint::mdfunction < numint::vector_z, 3 > mdf;
        mdf.func = &Ftor_one::exec;
        mdf.param = &F;
        vector<complex<double> > ret(2, 0.);
        F.f = klaas_one_bound;
        res = numint::cube({integrator, 1.E-12, prec, 2000, 2000000}, mdf, lower, upper, ret, count, 0);
        fsi_grid[level][mm][i][j][k] = ret[0];
        fsi_ct_grid[level][mm][i][j][k] = ret[1];

      }
//       cout << i << " " << j << " " << k << " " << level << " " << mm << fsi_grid[level][mm][i][j][k] << " " << fsi_ct_grid[level][mm][i][j][k] <<
//       " " << res << " " << count << endl;
    }
  }
}

//calc glauberphases for one gridpoint,only CT grid
void GlauberGrid::calcGlauberphasesCt(const int i, const int j, const int k) {
  for (int level = 0; level < getPnucleus()->getTotalLevels(); level++) {
    for (int mm = 0; mm < ((getPnucleus()->getJ_array()[level] + 1) / 2); mm++) {
      int res = 90;
      unsigned count = 0;
      double deeserror = 0.;
      if (getParticles().size() == 1 && getParticles()[0].getCosTheta() == 1.) {
        throw std::invalid_argument(nucqcd::ErrorMessage() << "You should be using the OneGlauberGrid class boy!" );
      }
      else if (getParticles().size() == 1 && useTiltedFrame) {
        calcTilted(i, j, k, level, mm, true);
      }
      else {
        numint::array < double, 3 > lower = { {0., -1., 0.} };
        numint::array < double, 3 > upper = { {getPnucleus()->getRange(), 1., 2. * PI} };

        GlauberGrid::Ftor_one F;
        F.grid = this;
        F.level = level;
        F.mm = mm;
        numint::mdfunction < numint::vector_z, 3 > mdf;
        mdf.func = &Ftor_one::exec;
        mdf.param = &F;
        vector<complex<double> > ret(1, 0.);
        F.f = klaas_one_bound_ct;
        res = numint::cube({integrator, 1.E-12, prec, 2000, 2000000}, mdf, lower, upper, ret, count, 0);
        fsi_ct_grid[level][mm][i][j][k] = ret[0];

      }
//       cout << i << " " << j << " " << k << " " << level << " " << mm << fsi_grid[level][mm][i][j][k] << " " << fsi_ct_grid[level][mm][i][j][k] <<
//       " " << res << " " << count << endl;
    }
  }
}

void GlauberGrid::klaas_one_bound(numint::vector_z & results, double r, double costheta, double phi, GlauberGrid & grid, int level, int m) {
  double sintheta = sqrt(1. - costheta * costheta);
  results = numint::vector_z(2, 1.);
  if (r > grid.getPnucleus()->getRange())
    return;
  double cosphi, sinphi;
  sincos(phi, &sinphi, &cosphi);
  
  for (size_t it = 0; it < grid.getParticles().size(); it++) {
    double zmom = grid.getParticles()[it].calcZ(r, costheta, sintheta, cosphi, sinphi);
    bool check = (zmom > grid.getParticles()[it].getHitz());
    if (grid.getParticles()[it].getIncoming())
      check = !check;
    if (check) {
      complex < double >temp = grid.getParticles()[it].getScatterfront(level, grid.getPnucleus())
        * exp(-grid.getParticles()[it].getBdist(r, costheta, sintheta, cosphi, sinphi, zmom)
              / (2. * grid.getParticles()[it].getBetasq(level, grid.getPnucleus())));
      results[0] *= 1. - temp;
      results[1] *= 1. - temp * grid.getParticles()[it].getCTsigma(zmom);
    }
  }
  double wf = (power(grid.getPnucleus()->getWave_F(level, r), 2) * grid.getPnucleus()->getYminkappacos(level, m, costheta)
               + power(grid.getPnucleus()->getWave_G(level, r), 2) * grid.getPnucleus()->getYkappacos(level, m, costheta));
  for (int i = 0; i < 2; ++i)
    results[i] *= wf;
  return;
}

void GlauberGrid::klaas_one_bound_ct(numint::vector_z & results, double r, double costheta, double phi, GlauberGrid & grid, int level, int m) {
  double sintheta = sqrt(1. - costheta * costheta);
  results = numint::vector_z(1, 1.);
  if (r > grid.getPnucleus()->getRange())
    return;
  double cosphi, sinphi;
  sincos(phi, &sinphi, &cosphi);
  
  for (size_t it = 0; it < grid.getParticles().size(); it++) {
    double zmom = grid.getParticles()[it].calcZ(r, costheta, sintheta, cosphi, sinphi);
    bool check = (zmom > grid.getParticles()[it].getHitz());
    if (grid.getParticles()[it].getIncoming())
      check = !check;
    if (check) {
      results[0] *= 1. - grid.getParticles()[it].getScatterfront(level, grid.getPnucleus())
        * exp(-grid.getParticles()[it].getBdist(r, costheta, sintheta, cosphi, sinphi, zmom)
              / (2. * grid.getParticles()[it].getBetasq(level, grid.getPnucleus())))
        * grid.getParticles()[it].getCTsigma(zmom);
    }
  }
  results[0] *= (power(grid.getPnucleus()->getWave_F(level, r), 2) * grid.getPnucleus()->getYminkappacos(level, m, costheta)
                 + power(grid.getPnucleus()->getWave_G(level, r), 2) * grid.getPnucleus()->getYkappacos(level, m, costheta));
  return;
}

namespace {
// the weight of the nucleons of one shell and m: squared radial wave functions times the angular part (as in klaas_one_bound)
double wavefunctionWeight(MeanFieldNucleus *n, int level, int m, double r, double costheta) {
  return power(n->getWave_F(level, r), 2) * n->getYminkappacos(level, m, costheta)
         + power(n->getWave_G(level, r), 2) * n->getYkappacos(level, m, costheta);
}

// integrand of the weight norm: independent of phi
struct WeightNormFtor {
  static void exec(const numint::array<double,2> &x, void *param, numint::vector_d &ret) {
    WeightNormFtor &p = *static_cast<WeightNormFtor *>(param);
    ret = numint::vector_d(1, wavefunctionWeight(p.nucleus, p.level, p.mm, x[0], x[1]));
  }
  MeanFieldNucleus *nucleus;
  int level, mm;
};
}  // namespace

/*! integrator functor of the coordinates (b, z, phi) around the momentum of the particle */
struct GlauberGrid::Ftor_tilted {
  /*! integrandum function: x = (b, z, phi) */
  static void exec(const numint::array<double,3> &x, void *param, numint::vector_d &ret) {
    Ftor_tilted &p = *static_cast<Ftor_tilted *>(param);
    klaas_tilted(ret, x[0], x[1], x[2], *p.grid, p.level, p.mm, p.u, p.w);
  }
  GlauberGrid *grid; /*!< the grid */
  int level; /*!< shell */
  int mm; /*!< index in m_j */
  double u[3]; /*!< unit vector of phi = 0 (FastParticle::getTiltedFrame) */
  double w[3]; /*!< unit vector perpendicular to the momentum and to u */
};

//integrand in the coordinates (b, z, phi) around the momentum of the particle: the weight times the Jacobian b / r^2 (the weight
//is per dr dcos(theta) dphi of the lab) and the Gaussian profile; results: without and with the CT factor
void GlauberGrid::klaas_tilted(numint::vector_d &results, double b, double z, double phi, GlauberGrid &grid, int level, int mm,
                               const double u[3], const double w[3]) {
  results = numint::vector_d(2, 0.);
  const double r = std::sqrt(b * b + z * z);
  if (r > grid.getPnucleus()->getRange()) return;
  FastParticle &part = grid.getParticles()[0];
  double cosphi, sinphi;
  sincos(phi, &sinphi, &cosphi);
  const double hbn = part.getHitbnorm();
  // lab cos(theta) of the point: its z component over r
  const double pz = b * cosphi * u[2] + b * sinphi * w[2] + z * part.getEz();
  const double wf = wavefunctionWeight(grid.getPnucleus(), level, mm, r, pz / r) / (r * r) * b
    * std::exp(-(b * b + hbn * hbn - 2. * b * hbn * cosphi) / (2. * part.getBetasq(level, grid.getPnucleus())));
  results[0] = wf;
  results[1] = wf * part.getCTsigma(z);
}

double GlauberGrid::wfNorm(int level, int mm) {
  if (wfnorm.empty()) {
    wfnorm.resize(getPnucleus()->getTotalLevels());
    for (int s = 0; s < getPnucleus()->getTotalLevels(); s++) wfnorm[s].assign((getPnucleus()->getJ_array()[s] + 1) / 2, -1.);
  }
  double &value = wfnorm[level][mm];
  if (value < 0.) {
    // independent of phi, of the hit point and of the particle: a smooth 2D integral, done to high precision once
    WeightNormFtor f2{getPnucleus(), level, mm};
    numint::mdfunction < numint::vector_d, 2 > mdf;
    mdf.func = &WeightNormFtor::exec;
    mdf.param = &f2;
    numint::array < double, 2 > lower = { {0., -1.} };
    numint::array < double, 2 > upper = { {getPnucleus()->getRange(), 1.} };
    std::vector<double> ret(1, 0.);
    unsigned count = 0;
    numint::cube({integrator, 1.E-12, 1.E-8, 2000, 2000000}, mdf, lower, upper, ret, count, 0);
    value = 2. * PI * ret[0];
  }
  return value;
}

void GlauberGrid::integrateTilted(int level, int mm, std::vector<double> &ret) {
  const double range = getPnucleus()->getRange();
  FastParticle &part = getParticles()[0];
  ret.assign(2, 0.);
  Ftor_tilted F;
  F.grid = this;
  F.level = level;
  F.mm = mm;
  part.getTiltedFrame(F.u, F.w);
  // the particle scatters on the nucleons it still has to pass (z > hitz), or has passed (an incoming one)
  numint::array < double, 3 > lower = { {1.E-06, part.getIncoming() ? -range : part.getHitz(), 0.} };
  numint::array < double, 3 > upper = { {range, part.getIncoming() ? part.getHitz() : range, 2. * PI} };
  unsigned count = 0;
  numint::mdfunction < numint::vector_d, 3 > mdf;
  mdf.func = &Ftor_tilted::exec;
  mdf.param = &F;
  if (lower[1] < upper[1])
    numint::cube({integrator, 1.E-12, prec, 2000, 2000000}, mdf, lower, upper, ret, count, 0);
  evalCount = count;
}

void GlauberGrid::calcTilted(const int i, const int j, const int k, int level, int mm, bool onlyCt) {
  std::vector<double> ret;
  integrateTilted(level, mm, ret);
  const double norm = wfNorm(level, mm);
  const complex<double> front = getParticles()[0].getScatterfront(level, getPnucleus());
  // the integral of weight * (1 - amplitude * profile) over the nucleons the particle meets, the weight alone elsewhere
  if (!onlyCt) fsi_grid[level][mm][i][j][k] = norm - front * ret[0];
  fsi_ct_grid[level][mm][i][j][k] = norm - front * ret[1];
}

}  // namespace nucqcd

