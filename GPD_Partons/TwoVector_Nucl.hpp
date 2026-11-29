#ifndef TWOVECTOR_NUCL_HPP
#define TWOVECTOR_NUCL_HPP

#include <vector>
#include <cmath>
#include <iostream>
#include <cstdarg>
#include <cstdlib>
#include <Tools/WaveFunctions/Deuteron.hpp>
#include <complex>
#include <Integrator/numint/numint.hpp>
#include <Tools/WaveFunctions/InterpolatingWavefunction.hpp>
#include <GPD_Partons/GPD_T_Nucl_grid.hpp>


#include <partons/Partons.h>
#include <partons/modules/running_alpha_strong/RunningAlphaStrongStandard.h>
#include <partons/services/GPDService.h>

namespace nucqcd {


/**
 * @brief Class implements two vector meson production cross section for the nucleon case, various cross sections: both incoming L and T (virtual) photon; both L and T rho meson
 * 
 */
class TwoVector_Nucl{

public:

/**
 * @brief enumeration to pass rhoT or rhoL polarization (which determins chiral even or odd GPDs)
 * 
 */
  enum Rho_pol { krhoL=1,     ///<   longitudinal rho polarization
		       krhoT=2, ///< transverse rho polarization ///< transverse rho polarization
           kaxial=3 ///< pseudescalar meson
  };


/**
 * @brief enumeration used to pass which photon polarization cross section to calculate
 * 
 */
  enum Photon_pol { kgammaL=1,     ///<   longitudinal photon polarization
		       kgammaT=2 ///< transverse photon polarization
  };


/**
 * @brief Construct a new TwoVector_Nucl object,  used to calculate cross sections
 * 
 * @param pGPDService GPD service from PARTONS
 * @param pGPDModel GPD model from PARTONS
 * @param pRunningAlphaStrongModule alpha_S from PARTONS
 */
TwoVector_Nucl(PARTONS::GPDService* pGPDService, PARTONS::GPDModule* pGPDModel, PARTONS::RunningAlphaStrongModule* pRunningAlphaStrongModule);

/**
 * @brief Destructor
 * 
 */
~TwoVector_Nucl(){;}


/**
 * @brief calculate the photoproduction Cross section for two vector polarization, general function, pass
 * 
 * @param[out] [nb/GeV^4] results various cross section calculations <<ADD indices>>
 * @param scale [GeV^2] factorization and renorm scale
 * @param xi [] skewness
 * @param Q2 [GeV^2] incoming virtual photon 4mom sq.
 * @param psq [GeV^2] virtuality of hard Pomeron
 * @param gammapol [kgammaT] gamma_transverse [kgammaL] gamma_longitudinal
 * @param rhopol [krhoT] Transverse [krhoL] Longitudinal
 * @param max_integrationsteps number of integration steps in du,dz integral.  1E04 is good value above Q^2=.01, below take 2E05
 * @
 * 
 */
void getCross_twovector(std::vector<double> & results, const double scale, const double xi, const double Q2, const double psq, 
                          TwoVector_Nucl::Photon_pol gammapol, TwoVector_Nucl::Rho_pol rhopol, const int max_integrationsteps);


/**
 * @brief calculate the photoproduction Cross section for two vector polarization, general function, dtrho ds2 dtN
 * 
 * @param[out] [nb/GeV^6] results various cross section calculations <<ADD indices>>
 * @param scale [GeV^2] factorization and renorm scale
 * @param s_eN [GeV^2] invariant mass eN system
 * @param y [] q.pn/pe.pn
 * @param Q2 [GeV^2] incoming virtual photon 4mom sq.
 * @param trho [GeV^2] momentum transfer to rho ~ virtuality of hard Pomeron
 * @param tN [GeV^2] momentum transfer to nucleon
 * @param s2 [GeV^2] invariant mass of meson proton system (GPD part)
 * @param gammapol [kgammaT] gamma_transverse [kgammaL] gamma_longitudinal
 * @param rhopol [krhoT] Transverse [krhoL] Longitudinal
 * @param max_integrationsteps number of integration steps in du,dz integral.  1E04 is good value above Q^2=.01, below take 2E05
 * @
 * 
 */
void getCross_twovector_ds2(std::vector<double> & results, const double scale, const double s_eN, const double y,
                                 const double Q2, const double trho, const double tN, const double s2, 
                          TwoVector_Nucl::Photon_pol gammapol, TwoVector_Nucl::Rho_pol rhopol, const int maxintsteps);


/**
 * @brief calculate the electroproduction Cross section for two vector polarization, general function, pass
 * 
 * @param[out] results_total [nb/GeV^4] results various electroproduction cross section calculations <<ADD indices>>
 * @param[in] resultsL [nb/GeV^4] results various gammaL cross section calculations <<ADD indices>>
 * @param[in] resultsT [nb/GeV^4] results various gammaT cross section calculations <<ADD indices>>
 * @param y [] fractional energy loss of scattered electron
 * @param Q2 [GeV^2] Qsquared
 * 
 * 
 */
void getElectro_Cross_twovector(std::vector<double> & results_total, std::vector<double> & resultsL, std::vector<double> & resultsT,
                        const double y, const double Q2);





private:


static void integrandum_rho_general(numint::vector_z &, double u, double z, double xi, double mandelstam_t, double scale, 
                                      double psq, double Qsq, int spinout, int spinin, TwoVector_Nucl::Rho_pol rhopol,
                                      TwoVector_Nucl::Photon_pol gamma,  TwoVector_Nucl& twovector);



PARTONS::GPDService* pGPDService; ///< GPD service from PARTONS
PARTONS::GPDModule* pGPDModel; ///< GPD model from PARTONS
PARTONS::RunningAlphaStrongModule* pRunningAlphaStrongModule; ///< alpha_S from PARTONS

GPD_T_Nucl_grid gpdTgrid;
};

}  // namespace nucqcd


#endif