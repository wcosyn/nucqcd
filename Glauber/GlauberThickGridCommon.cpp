#include <Glauber/GlauberThickGridCommon.hpp>

#include <Tools/Core/ErrorMessage.hpp>
#include <Tools/Core/ForkPool.hpp>
#include <Integrator/numint/cube.hpp>
#include <Tools/Core/constants.hpp>

#include <cassert>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace std;

namespace nucqcd {

GlauberThickGridCommon::GlauberThickGridCommon(int nvariants, int r_grid, int cth_grid, int phi_grid, MeanFieldNucleusThick *pnuclthick,
                                               double prec, IntegrationMethod integrator, std::string dir)
  : AbstractFsiCTGrid(r_grid, cth_grid, phi_grid, pnuclthick, prec, integrator, dir),
    variants(nvariants), pnucleusthick(pnuclthick), fsicorrelator(pnuclthick, 90, 90, dir), error(0.) {
  number_of_grids = 2 * nvariants;
  // [variant][nucleon: 0 neutron, 1 proton] of an array of (r, cos theta, phi) points, set to zero
  const Grid3D<complex<double> > points(getRgrid() + 1, getCthgrid() + 1, getPhigrid() + 1);
  fsi_grid.assign(variants, std::vector<Grid3D<complex<double> > >(2, points));
  fsi_ct_grid.assign(variants, std::vector<Grid3D<complex<double> > >(2, points));
}

GlauberThickGridCommon::~GlauberThickGridCommon() {
}

int GlauberThickGridCommon::getGridNumber(GridVariant variant) const {
  const int bits = static_cast<int>(variant);
  const int srcdecay = bits & 3;  // bit 0 SRC, bit 1 decay
  if (srcdecay >= variants) return -1;
  return ((bits & 4) ? variants : 0) + srcdecay;  // bit 2: CT, the CT grids follow the others
}

void GlauberThickGridCommon::setFilenames(string dir) {
  AbstractFsiCTGrid::setFilenames(dir + "Thick.");
}

complex<double> GlauberThickGridCommon::interpolateVariant(const std::vector<std::vector<Grid3D<std::complex<double> > > > &array, int variant) {
  if (!filledallgrid) {
    throw std::logic_error(nucqcd::ErrorMessage() << "You have to fill the grids first!");
  }
  return pow(getInterp(array[variant][0]), getPnucleus()->getN() - getNeutronKnockout())
    * pow(getInterp(array[variant][1]), getPnucleus()->getZ() - getProtonKnockout());
}

complex<double> GlauberThickGridCommon::getFsiGridN_interp(int grid) {
  if (grid < 0 || grid >= 2 * variants) {
    throw std::invalid_argument(nucqcd::ErrorMessage() << "grid number not supported");
  }
  return grid < variants ? interpolateVariant(fsi_grid, grid) : interpolateVariant(fsi_ct_grid, grid - variants);
}

void GlauberThickGridCommon::print_grid(int grid) {
  printKnockout();
  for (int i = 0; i <= getRgrid(); i++) {
    double r = float(i) * getPnucleus()->getRange() / getRgrid();
    for (int j = 0; j <= getCthgrid(); j++) {
      double costheta = -2. * j / getCthgrid() + 1.;
      for (int k = 0; k <= getPhigrid(); k++) {
        double phi = (getAllinplane() ? 1. : 2.) * PI * k / getPhigrid();
        if (std::isnan(phi)) phi = 0.;
        setinterp(r, costheta, phi);
        complex<double> value = getFsiGridN_interp(grid);
        cout << r << " " << costheta << " " << phi * nucqcd::rad_to_deg << " " << real(value) << " " << imag(value) << endl;
      }
    }
  }
}

bool GlauberThickGridCommon::closeToOne(bool ctOnly, int i, int j, int k) const {
  const MeanFieldNucleus *nucleus = getPnucleus();
  for (int v = 0; v < variants; v++) {
    if (!(abs(pow(fsi_ct_grid[v][0][i][j][k], nucleus->getN()) * pow(fsi_ct_grid[v][1][i][j][k], nucleus->getZ())) > 0.999999)) return false;
    if (!ctOnly && !(abs(pow(fsi_grid[v][0][i][j][k], nucleus->getN()) * pow(fsi_grid[v][1][i][j][k], nucleus->getZ())) > 0.999999))
      return false;
  }
  return true;
}

void GlauberThickGridCommon::constructAllGrids() { constructGrids(false); }
void GlauberThickGridCommon::constructCtGrid() { constructGrids(true); }

void GlauberThickGridCommon::setHitPoint(int i, int j, int k) {
  r_hit = float(i) * getPnucleus()->getRange() / getRgrid();
  costheta_hit = -2. * j / getCthgrid() + 1.;
  sintheta_hit = sqrt(1. - costheta_hit * costheta_hit);
  phi_hit = (getAllinplane() ? 1. : 2.) * PI * k / getPhigrid();
  if (std::isnan(phi_hit)) phi_hit = 0.;
  sincos(phi_hit, &sinphi_hit, &cosphi_hit);
  for (size_t it = 0; it < getParticles().size(); it++) {
    getParticles()[it].setHitcoord(r_hit, costheta_hit, sintheta_hit, cosphi_hit, sinphi_hit);
  }
}

void GlauberThickGridCommon::constructGrids(bool ctOnly) {
  // The loops over the grid points, one slice of constant r at a time. A point where all factors are within 1e-6 of one (the
  // "threshold") makes the points at larger r with the same angles one too, which saves computing time; the point at r = 0
  // and the points along the z axis (cos theta = +-1) are computed for one phi and copied to all of them.
  // The points of a slice do not depend on each other, so they are computed by up to `processes` processes (run_forked);
  // the threshold only acts from the next slice on.
  const int cth = getCthgrid(), nphi = getPhigrid();
  std::vector<std::vector<int> > treshold(cth + 1, std::vector<int>(nphi + 1, 0));
  const size_t nvalues = size_t(variants) * 2 * (ctOnly ? 1 : 2) * 2;  // complex values of a grid point in all arrays

  for (int i = 0; i <= getRgrid(); i++) {
    // the points that are computed, and the ones that are one already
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
      if (closeToOne(ctOnly, i, j, k)) {
        treshold[j][k] = 1;
        if (j == 0 || j == cth) {
          for (int ll = 1; ll <= nphi; ll++) treshold[j][ll] = 1;
        }
      }
      if (i == 0) {  // r=0 symmetry shortcut
        for (int jj = 0; jj <= cth; jj++) {
          for (int kk = 0; kk <= nphi; kk++) {
            for (int src = 0; src < variants; src++) {
              for (int proton = 0; proton < 2; proton++) {
                if (!ctOnly) fsi_grid[src][proton][i][jj][kk] = fsi_grid[src][proton][0][0][0];
                fsi_ct_grid[src][proton][i][jj][kk] = fsi_ct_grid[src][proton][0][0][0];
              }
            }
          }
        }
      }
      else if (j == 0 || j == cth) {  // theta=0 or Pi symmetry shortcut
        for (int kk = 1; kk <= nphi; kk++) {
          for (int src = 0; src < variants; src++) {
            for (int proton = 0; proton < 2; proton++) {
              if (!ctOnly) fsi_grid[src][proton][i][j][kk] = fsi_grid[src][proton][i][j][0];
              fsi_ct_grid[src][proton][i][j][kk] = fsi_ct_grid[src][proton][i][j][0];
            }
          }
        }
      }
    }
    // treshold reached, fill with 1s
    for (const auto &one : ones) {
      for (int s = 0; s < variants; s++) {
        for (int mm = 0; mm < 2; mm++) {
          if (!ctOnly) fsi_grid[s][mm][i][one.first][one.second] = 1.;
          fsi_ct_grid[s][mm][i][one.first][one.second] = 1.;
        }
      }
    }
  }
}

void GlauberThickGridCommon::packPoint(bool ctOnly, int i, int j, int k, double *out) const {
  for (const auto *array : {&fsi_grid, &fsi_ct_grid}) {
    if (ctOnly && array == &fsi_grid) continue;
    for (int src = 0; src < variants; src++) {
      for (int proton = 0; proton < 2; proton++) {
        const std::complex<double> v = (*array)[src][proton][i][j][k];
        *out++ = v.real();
        *out++ = v.imag();
      }
    }
  }
}

void GlauberThickGridCommon::unpackPoint(bool ctOnly, int i, int j, int k, const double *in) {
  for (auto *array : {&fsi_grid, &fsi_ct_grid}) {
    if (ctOnly && array == &fsi_grid) continue;
    for (int src = 0; src < variants; src++) {
      for (int proton = 0; proton < 2; proton++) {
        (*array)[src][proton][i][j][k] = std::complex<double>(in[0], in[1]);
        in += 2;
      }
    }
  }
}

namespace {
// reading and writing a 5D array in the order of the cache files: variant, nucleon, r, cos theta, phi
template <class F>
void for_all_points(std::vector<std::vector<Grid3D<std::complex<double> > > > &grid, F f) {
  for (auto &variant : grid)
    for (auto &nucleon : variant)
      for (auto &value : nucleon) f(value);  // r, cos theta, phi: phi runs fastest
}
}  // namespace

void GlauberThickGridCommon::readinFsiGrid(ifstream &infile) {
  if (infile.peek() == std::ifstream::traits_type::eof()) {
    cerr << "File is empty " << getFsi_Filename() << endl;
    assert(1 == 0);
  }
  for_all_points(fsi_grid,
                 [&infile](complex<double> &v) { infile.read(reinterpret_cast<char *>(&v), sizeof(complex<double>)); });
}

void GlauberThickGridCommon::readinFsiCtGrid(ifstream &infile) {
  if (infile.peek() == std::ifstream::traits_type::eof()) {
    cerr << "File is empty " << getFsi_Ct_Filename() << endl;
    assert(1 == 0);
  }
  for_all_points(fsi_ct_grid,
                 [&infile](complex<double> &v) { infile.read(reinterpret_cast<char *>(&v), sizeof(complex<double>)); });
}

void GlauberThickGridCommon::writeoutFsiGrid(ofstream &outfile) {
  for_all_points(fsi_grid,
                 [&outfile](complex<double> &v) { outfile.write(reinterpret_cast<char *>(&v), sizeof(complex<double>)); });
}

void GlauberThickGridCommon::writeoutFsiCtGrid(ofstream &outfile) {
  for_all_points(fsi_ct_grid,
                 [&outfile](complex<double> &v) { outfile.write(reinterpret_cast<char *>(&v), sizeof(complex<double>)); });
}


namespace {
/*! integrator functor of the tilted frame */
struct TiltedFtor {
  static void exec(const numint::array<double,3> &x, void *param, numint::vector_d &ret) {
    TiltedFtor &p = *static_cast<TiltedFtor *>(param);
    p.f(ret, x[0], x[1], x[2], *p.grid, p.proton, p.frame);
  }
  GlauberThickGridCommon *grid;
  int proton;
  GlauberThickGridCommon::TiltedFrame frame;
  GlauberThickGridCommon::TiltedIntegrand f;
};
}  // namespace

std::complex<double> GlauberThickGridCommon::tiltedPhase(int proton, const std::vector<double> &ret, int index, double src) {
  const std::complex<double> front = getParticles()[0].getScatterfront(proton);
  if (index % 2) return (ret.back() - front * ret[index]) * src;
  return 1. - front * ret[index];
}

void GlauberThickGridCommon::srcNormIntegrand(numint::vector_d &results, double b, double z, double phi, GlauberThickGridCommon &grid,
                                              int proton, const TiltedFrame &frame) {
  results = numint::vector_d(1, 0.);
  TiltedPoint p;
  if (tiltedPoint(grid, b, z, phi, proton, frame, p)) results[0] = p.dens * p.src;
}

bool GlauberThickGridCommon::tiltedPoint(GlauberThickGridCommon &grid, double b, double z, double phi, int proton,
                                         const TiltedFrame &frame, TiltedPoint &point) {
  const double r = std::sqrt(b * b + z * z);
  if (r > grid.getPnucleus()->getRange()) return false;
  FastParticle &part = grid.getParticles()[0];
  double cosphi, sinphi;
  sincos(phi, &sinphi, &cosphi);
  const double hbn = part.getHitbnorm();
  point.dens = grid.getPnucleusthick()->getDensity(r, proton) / (r * r) * b;
  point.fsi = point.dens *
    std::exp(-(b * b + hbn * hbn - 2. * b * hbn * cosphi) / (2. * part.getBetasq(proton)));
  // lab coordinates of the point: b cos(phi) u + b sin(phi) w + z e, and its distance to the hit point
  const double px = b * cosphi * frame.u[0] + b * sinphi * frame.w[0] + z * part.getEx();
  const double py = b * cosphi * frame.u[1] + b * sinphi * frame.w[1] + z * part.getEy();
  const double pz = b * cosphi * frame.u[2] + b * sinphi * frame.w[2] + z * part.getEz();
  const double dx = px - grid.getR_hit() * grid.getSintheta_hit() * grid.getCosphi_hit();
  const double dy = py - grid.getR_hit() * grid.getSintheta_hit() * grid.getSinphi_hit();
  const double dz = pz - grid.getR_hit() * grid.getCostheta_hit();
  point.src = grid.getFsiCorrelator().correlation(std::sqrt(dx * dx + dy * dy + dz * dz))
              * grid.getFsiCorrelator().getCorrGrid_interp(r, pz / r, proton);
  return true;
}

void GlauberThickGridCommon::integrateTilted(int proton, TiltedIntegrand f, int nresults, int maxeval, std::vector<double> &ret) {
  const double range = getPnucleusthick()->getRange();
  FastParticle &part = getParticles()[0];
  ret.assign(nresults, 0.);
  // the frame
  TiltedFtor F;
  F.grid = this;
  F.proton = proton;
  F.f = f;
  part.getTiltedFrame(F.frame.u, F.frame.w);
  // the particle scatters on the nucleons it still has to pass (z > hitz), or has passed (an incoming one)
  numint::array < double, 3 > lower = { {1.E-06, part.getIncoming() ? -range : part.getHitz(), 0.} };
  numint::array < double, 3 > upper = { {range, part.getIncoming() ? part.getHitz() : range, 2. * PI} };
  unsigned count = 0;
  numint::mdfunction < numint::vector_d, 3 > mdf;
  mdf.func = &TiltedFtor::exec;
  mdf.param = &F;
  if (lower[1] < upper[1])
    numint::cube({integrator, 1.E-12, prec, 2000, maxeval}, mdf, lower, upper, ret, count, 0);
  evalCount = count;
  // the SRC normalization: the same integration over all z of dens * src
  F.f = srcNormIntegrand;
  lower[1] = -range;
  upper[1] = range;
  std::vector<double> srcnorm(1, 0.);
  // N is a narrow peak at the hit point (the correlation function): at the precision of the other integrals the
  // integrator stops too early (errors of 3e-3 at prec 1e-3), at prec/100 the error is ~1e-4. The cost is small.
  numint::cube({integrator, 1.E-12, 0.01 * prec, 2000, maxeval}, mdf, lower, upper, srcnorm, count, 0);
  evalCount += count;
  ret.push_back(srcnorm[0]);
}

}  // namespace nucqcd
