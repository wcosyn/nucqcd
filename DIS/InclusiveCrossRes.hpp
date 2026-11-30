/*! \file InclusiveCrossRes.hpp 
 * \brief Contains declaration of class InclusiveCrossRes, computes deuteron inclusive cross sections based on resonance model
 * \author Wim Cosyn
 * \date 29/08/2012
 * 
 * \addtogroup DIS
 * @{
 */
#ifndef INCLUSIVECROSSRES_HPP
#define INCLUSIVECROSSRES_HPP

#include <string>
#include <memory>
#include <Tools/Kinematics/ElectronKinematics.hpp>
#include <Tools/StructureFunctions/DeuteronStructure.hpp>
#include <Tools/WaveFunctions/Deuteron.hpp>
#include <Tools/Kinematics/Kinematics2to2.hpp>
#include <DIS/Resonance.hpp>
#include <Integrator/numint/numint.hpp>
#include <Integrator/numint/cube.hpp>
#include <complex>
#include <vector>

namespace nucqcd {



/*! \brief A class that computes inclusive deuteron cross sections based on a resonance model
 *
 * The final-state interactions in inclusive DIS on the deuteron are modelled with a set of
 * resonances (Resonance) that rescatter off the spectator nucleon, see W. Cosyn, W. Melnitchouk
 * and M. Sargsian, Phys. Rev. C 89, 014612 (2014).
 *
 * The plane-wave integral over (p_r, cos theta) is done with numint::cube_adaptive. The FSI part, for each pair of
 * resonances, is a four-dimensional integral over (p_r, cos theta, q_t, phi_q), with cos theta mapped onto the range allowed
 * by W_X > m. Its integrand is smooth but changes sign (the contributions largely cancel), which makes adaptive
 * integration slow and its error estimate unreliable, so it uses fixed Gauss-Legendre grids in p_r, cos theta and q_t and a
 * periodic trapezoid rule in phi_q (over [0, pi], the integrand is symmetric under phi_q -> -phi_q); convergence with the number of points is in the ROADMAP (until 2026-11 these were
 * nested rombergerN calls, which were not converged at their default precision: the result changed by 6% from 1e-4 to
 * 1e-5). Which of the variants of the resonance model produced the curves of the
 * paper is not recorded here (to check by the author); progs/incldis/disincres is a related, separate implementation
 * (InclusiveCross with discrete resonance masses).
 * \note The FSI sum over the resonances can cancel exactly: with coefficients +-1/sqrt(2) and with the resonance masses entering
 * only through sigma(Q^2) (the slope), `fixprop` = 0 or `symm` = 1, the two resonances give the same amplitude and the pair
 * integrals sum to zero. `fixprop` = 1 with `symm` = 0 or -1 does not cancel.
 */

class InclusiveCrossRes{
  
public:
    /*! Constructor
   * \param elec Electron kinematics, see ElectronKinematics
     * \param proton photon interacting with proton [1] or neutron [0]
   * \param wavename Deuteron wave function name, see Deuteron
   * \param strucname which structure function parametrization ["CB"=Christy-Bosted (SLAC above W^2 = 9 GeV^2, see NuclStructure), "SLAC", "Alekhin", or any other name of NuclStructure: "CTEQ", "MSTW", "LHAPDF:<set>", combinations such as "CB+LHAPDF:CT18LO@4"], see NuclStructure
   * \param symm parameter that controls symmetric or not rescatterings in the FSI
   * \param offshell which offshell parametrization do you want to use? <BR>
   * - 0: based on off-shell mass suppression (See M. Sargsian PRC82, 014612)
   * - 1: based on dipole FF suppression with cutoff lambda (See S. Jesschonek PRC78, 014007)
   * - 2: suppression with a off-shell beta parameter
   * - 3: no off-shell amplitude, fully suppressed
   * - 4: full off-shell amplitude, no suppression
   * \param fixprop fixed masses in the propagators [1] or not [0]
   * \param kin_choice affects parts of phase space of spectator that are included, too high spectator momenta are excluded
   * because of energy conservation, provides smooth transition between resonance tresholds
   */  
  InclusiveCrossRes(bool proton, std::string strucname, std::string wavename, ElectronKinematics &elec, 
		    int symm, int offshell, bool fixprop, int kin_choice);
    /*! Calculates the plane-wave inclusive cross section without any prefactors, just the deuteron structure functions time
   * momentum distribution
   * \param Q2 [MeV^2] Q^2 of virtual photon
   * \param x [] bjorken x
   * \return [] inclusive cross section without prefactors (structure functions times momentum distribution integrated)
   */
  double calc_F2Dinc(double Q2,double x);
  /*! Calculates the fsi inclusive cross section without any prefactors, just the deuteron structure functions time
   * momentum distribution
   * \param fsi1 [] inclusive fsi cross section without prefactors (structure functions times momentum distribution integrated)
   * calculated in one of two ways (see notes)
   * \param fsi2 [] other fsi formula
   * \param Q2 [MeV^2] Q^2 of virtual photon
   * \param x [] bjorken x
   */
  void calc_F2DincFSI(double &fsi1, double &fsi2, double Q2,double x);
  //void calc_F2DincFSI2(double &fsi1, double &fsi2, double Q2,double x);
  /*! add a Resonance instance to the vector containing all the resonances 
   * \param res Resonance instance you want to add
   */
  void addResonance(Resonance &res) {resonance_vec.push_back(res);} 
  std::vector<Resonance> & getResonance_vec() {return resonance_vec;} /*!< returns the vector with all the resonances */
  /*! relative precision of the integrals (default nucqcd::integration_prec); the plane-wave integral uses 1e-3 times this
   * \param prec relative precision */
  void setPrecision(double prec) {precision=prec;}
  /*! sets the number of points of the fixed Gauss-Legendre grids of the FSI integral (the integrand is smooth, see the class
   * description): the spectator momentum and the cosine of its angle (calc_F2DincFSI), and the transverse momentum
   * of the rescattering loop (Gauss-Legendre) and its azimuth (periodic trapezoid rule on [0, pi], the integrand is symmetric under phi -> -phi)
   * \param npr points in the spectator momentum, 0 to 1 GeV \param nu points in cos theta
   * \param nqt points in the transverse momentum, 0 to 1 GeV \param nphi points in the azimuth between 0 and pi */
  void setFsiGrid(int npr, int nu, int nqt, int nphi) {n_pr=npr; n_u=nu; n_qt=nqt; n_phi=nphi;}
  
private:
  double massi; /*!< [MeV] mass of nucleon that gets hit by photon */
  double massr; /*!< [MeV] mass of spectator nucleon */
  int symm; /*!< parameter that controls symmetric or asymmetric rescatterings in the FSI amplitude */
  bool fixprop; /*!< fixed masses in propagator [1] or not [0] */
  int t_choice;  /*!< affects how t is computed <BR> [0] = (pr-pr')^2 <BR> [1] = (pX-pX')^2 */
  int kin_choice; /*!< affects parts of phase space of spectator that are included,
      too high spectator momenta are excluded because of energy conservation, provides smooth transition between resonance tresholds */
  
  double przprime; /*!< [MeV] longitudinal spectator momentum after rescattering */
  double prz; /*!< [MeV] lingitudinal spectator momentum before rescattering */
  double Wxprime2; /*!< [MeV^2] invariant mass of the X that is paired with the spectator that gets integrated first */
  double otherWx2; /*!< [MeV^2] invariant mass of the other X that depends on the first ps integration */
  /*! which offshell parametrization do you want to use? <BR>
   * - 0: based on off-shell mass suppression (See M. Sargsian PRC82, 014612)
   * - 1: based on dipole FF suppression with cutoff lambda (See S. Jesschonek PRC78, 014007)
   * - 2: suppression with a off-shell beta parameter
   * - 3: no off-shell amplitude, fully suppressed
   * - 4: full off-shell amplitude, no suppression 
   */
  int offshellset;
  double precision; /*!< relative precision of the plane-wave integral, see setPrecision() */
  int n_pr; /*!< points of the Gauss-Legendre grid in the spectator momentum of the FSI integral, see setFsiGrid() */
  int n_u; /*!< points of the Gauss-Legendre grid in cos theta of the FSI integral, see setFsiGrid() */
  int n_qt; /*!< points of the Gauss-Legendre grid in the transverse momentum of the rescattering loop, see setFsiGrid() */
  int n_phi; /*!< points of the trapezoid rule in the azimuth (between 0 and pi) of the rescattering loop, see setFsiGrid() */

  

  std::unique_ptr<Deuteron::Wavefunction> wf; /*!< pointer to deuteron wave funtion, see Deuteron */
  ElectronKinematics electron; /*!< electron kinematis, see ElectronKinematics */
  DeuteronStructure structure;  /*!< deuteron structure functions object, see DeuteronStructure */

  std::vector<Resonance> resonance_vec; /*!< vector that contains Resonance instances, used in the FSI amplitude */
  
  /*! integrand of the plane-wave F2 (calc_F2Dinc): the spectator momentum and the cosine of its angle with q, the latter
   * mapped onto the allowed range [lo, hi] (the W_X^2 > m^2 limit) with a variable u in [0,1]
   * \param[out] result one component, the integrand (including the Jacobian of u and the momentum distribution)
   * \param pr [MeV] spectator momentum
   * \param u [] 0 to 1, cos theta = lo + u (hi - lo)
   * \param Q2 [MeV^2] Q^2 of the virtual photon
   * \param x [] Bjorken x */
  void planewave_integrand(numint::vector_d &result, double pr, double u, double Q2, double x);
  /*! the FSI integrand for one pair of resonances at a spectator momentum and angle: the structure functions and the
   * deuteron wave function there are computed once, and the loop of the rescattering (transverse momentum q_t and azimuth
   * phi_q) is integrated with an inner two-dimensional numint::cube
   * \param[out] result two components: the two FSI formulas of calc_F2DincFSI (spectator momentum of the first or the second
   * resonance integrated first), without the factors of calc_F2DincFSI
   * \param pr [MeV] spectator momentum
   * \param u [] 0 to 1, cos theta = lo + u (hi - lo), mapped onto the allowed range (W_X^2 > m^2) as in planewave_integrand
   * \param Q2 [MeV^2] Q^2 of the virtual photon
   * \param x [] Bjorken x
   * \param res1 index of the initial resonance
   * \param res2 index of the resonance after rescattering */
  void fsi_outer(numint::vector_d &result, double pr, double u, double Q2, double x, size_t res1, size_t res2);
  /*! one of the two FSI amplitudes at a point of the loop integration, shared by the four copies of this code that the
   * original had (the cuts, the off-shell part and the amplitude of the rescattering)
   * \param which 0: the spectator momentum of the first resonance integrated first (kinematics pkin, `first` = 1), 1: the
   * other order (`first` = 0)
   * \param qt [MeV] transverse momentum transferred in the rescattering
   * \param prt [MeV] transverse spectator momentum before the rescattering
   * \param pt2 [MeV^2] squared transverse spectator momentum after the rescattering
   * \param cosphiprime,sinphiprime azimuth of the spectator after the rescattering
   * \param Er [MeV] on-shell spectator energy before the rescattering
   * \param pkin gamma* + D -> X + N kinematics
   * \param wave the deuteron wave function components of the initial spectator momentum
   * \param res1,res2 indices of the resonances
   * \return the integrand, 0 outside the allowed phase space */
  double fsi_amplitude(int which, double qt, double prt, double pt2, double cosphiprime, double sinphiprime, double Er,
                       Kinematics2to2 &pkin, const std::complex<double> *wave, size_t res1, size_t res2);
  /*! recursive method to find the pole in the fsi integration, longitudinal part,
   * also determines intermediate mass
   * \param pt [MeV] final transverse spectator momentum
   * \param Er [MeV] final spectator on-shell energy
   * \param pkin kinematics object containing the gamma+D->X+N kinematics <BR>
   * in Kinematics2to2 language: deuteron is N, nucleon is Kaon, X is hyperon
   * \param first which resonance comes first in the amplitude
   * \param res1 index of the initial resonance
   * \param res2 index of the resonance after rescattering
   */  
  void get_prz(double pt, double Er, Kinematics2to2 *pkin, int first, size_t res1, size_t res2);
 /*! gives you the scatter amplitude of the final-state interaction
   * \param t [MeV^2] momentum transfer squared
   * \param Q2 [MeV^2] Q^2 of the virtual photon
   * \param res1 index of the initial resonance
   * \param res2 index of the resonance after rescattering
   * \return \f$ \sigma_{tot} (I+\epsilon) e^{\beta t/2} multiplied by the relevant coefficients of the resonances \f$
   */  
  std::complex<double> scatter(double t, double Q2, size_t res1, size_t res2);
};


}  // namespace nucqcd

/*! @} */
#endif