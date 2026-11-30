/*! \file PionTCross.hpp 
 * \brief Contains declaration of class PionTCross, used to compute A(e,e'pi) transparencies, based on a factorized model (distorted momentum distributions)
 * \author Wim Cosyn
 * \date 02/04/2025
 * 
 * \addtogroup Knockout
 * @{
 */
#ifndef PIONTCROSS_HPP
#define PIONTCROSS_HPP


#include <memory>
#include <vector>
#include <Glauber/MeanFieldNucleusThick.hpp>
// #include <Tools/Kinematics/Kinematics2to2.hpp>
#include <Glauber/DistMomDistrGrid.hpp>
#include <Glauber/GlauberGridThick.hpp>
#include <Glauber/FastParticle.hpp>
#include <map>

namespace nucqcd {



/*! \brief A class used to compute A(e,e'rho) cross sections & transparencies*/
class PionTCross{
public:
  /*! Constructor
   * \param nucleus nucleus [0-7] =[He,C,O,Fe,Pb,Al,Cu,Au]
   * \param pmax [MeV] maximum missing momentum in integrations 
   * \param dir share dir where all input is located
   * \param userset do we want to set sigma ourselves?
   * \param usersigma [mb] user chosen value of sigma_tot rho-nucleon scattering
   * \param precision precision you want in the integrations
   * \param integrator which integrator: numint::IntegrationMethod::Romberg (numint::cube_romb) or numint::IntegrationMethod::Adaptive (numint::cube_adaptive); ; the Cuba methods also work but were only benchmarked on the A(e,e'p) amplitude and the Glauber grids (docs/integrator_benchmark.md, Part D); integers and names convert with nucqcd::integration_method()
   * \param maxEval max # of function evaluations in the pm integration
   */
  PionTCross(const int nucleus, const double pmax, const std::string dir, 
	    const bool userset, const double usersigma, const double precision, IntegrationMethod integrator,
	    const int maxEval
 	  );
  // not copyable or movable: the grids point to the member nucleusthick
  PionTCross(const PionTCross&) = delete;
  PionTCross& operator=(const PionTCross&) = delete;
  /*! Calculate cross section integrated over z at fixed t, cross section is dsigma/dEe'dOmega_e'dtdphi
   * \param results [???] all the different computed cross sections
   * \param Ebeam [MeV] beam energy
   * \param Eout [MeV] scattered electron energy
   * \param theta_e [rad] scattered electron angle w.r.t. beam
   */
  void getCross(double *results, const double Ebeam, const double Eout, const double theta_e);
  double getPrec() const{return prec;} /*!< returns the precision */
  int getNrofcross() const{return nrofcross;} /*!<returns number of different cross sections */
  const MeanFieldNucleusThick& getNucleusthick() const{return nucleusthick;} /*!< the nucleus */
  

  /**
   * @brief function that has parametrization for the free proton pion electroproduction cross section, taken from Tanja Horn's PhD thesis
   * 
   * @param t [GeV^2] Mandelstam t
   * @param Q2 [GeV^2] Q-squared
   * @param W [GeV] invariant mass
   * @param phipq [rad] azimuthal angle pion and electron plane
   * @param thetapq [rad] polar angle pion and electron plane
   * @param epsilon [] ratio of longitudinal to transverse virtual photon flux
   * @return double 
   */
  static double crosselectronfree(double t, double Q2, double W, double phipq, double thetapq, double epsilon);

private:
  std::string homedir; /*!< share dir where all input is located */
  double pmax; /*!< maximum p_miss in integrations*/
  bool userset; /*!< has sigma parameter been set by user?*/
  double usersigma; /*!< value of user set sigma_rho*/
  double prec; /*!< precision in the integrations */
  IntegrationMethod integrator; /*!< choice of integrator */
  int nrofcross; /*!< number of different cross sections (number of FSI grids + 1 for plane-wave */
  double abserror; /*!< absolute error in interations */
  int maxEval; /*!< max # of function evaluations in integration*/
  MeanFieldNucleusThick nucleusthick; /*!< nucleus instance */
  std::map<double,DistMomDistrGrid> distgridmap; /*!< map used to store distorted momentum distributions */
  std::vector<std::unique_ptr<GlauberGridThick>> pfsigrid; /*!< array of Glauber FSI grid, one for each shell level */
//   Kinematics2to2 *pkin;
//  FastParticle *prho;
 /*!Calculates an array of momentum distributions for all different FSI situations
   * \param results [fm^3] distorted momentum distributions
   * \param prho [MeV] rho momentum
   * \param thetarho [rad]  theta_rhoq
   * \param t [GeV^2] momentum transfer squared, hard_scale for CT
   * \param shell shell index
   * \param pm [MeV] missing momentum spherical coordinates
   * \param pmcostheta
   * \param pmphi
   */
  void getMomdistr(double *results, double prho, double thetarho, double t, int shell, 
			    double pm, double pmcostheta, double pmphi);
  /*! integrandum function (clean ones)*/
  static void dist_momdistr_integral(numint::vector_d & res, double Eout, double pm, double costheta, double phi, PionTCross & cross, double Ebeam, double theta_e);
  
  
  
  
};


}  // namespace nucqcd

/*! @} */
#endif