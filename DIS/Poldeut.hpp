/*! \file Poldeut.hpp 
 * \brief Contains declaration of class Poldeut, used to calculate observables for tagged spectator DIS with a polarized deuteron
 * Equation numbers refer to the poldeut.pdf draft.
 * \author Wim Cosyn
 * \date 31/03/2016
 * 
 * \addtogroup DIS
 * @{
 */

#ifndef POLDEUT_HPP
#define POLDEUT_HPP

#include <Tools/WaveFunctions/Deuteron.hpp>
#include <Tools/WaveFunctions/InterpolatingWavefunction.hpp>

#include <string>

namespace nucqcd {


/*! \brief A class that computes tagged spectator deuteron cross sections
 *
 * \par D-wave convention of the light-front densities
 * The light-front radial functions are \f$ f_0 = U(k)\sqrt{E_k/4\pi} \f$ and
 * \f$ f_2 = W(k)\sqrt{E_k/4\pi} \f$, with U and W taken directly from Deuteron::Wavefunction
 * (GetUp, GetWp; W(k) > 0 at low k, see the Deuteron::Wavefunction conventions), i.e. the wave
 * function \f$ [f_0 - f_2 S_{12}(\hat k)/\sqrt 8]\,\chi_{1M} \f$ up to normalization. The closed-form
 * densities (getLFdistributions, getLFdistributions_new) use the same D-wave sign convention as
 * Deuteron::Wavefunction::DeuteronPState: for example the tensor term of getLFdistributions equals
 * \f$ \frac{E_k}{2-\alpha_p}\,(\rho_{+1}+\rho_{-1}-2\rho_0)/6 \f$, with
 * \f$ \rho_M = \sum_{m_1 m_2} |\psi^M_{m_1 m_2}(\vec k)|^2 \f$ from DeuteronPState (checked numerically
 * for AV18, Paris and CD-Bonn; flipping the sign of W does not reproduce it).
 *
 * \par The three Bjorken x of the tagged deuteron
 * (definitions by the author; the notation differs between programs, so check which one an argument is)
 * - \f$ x_d = Q^2/(2 P_d\cdot q) \f$, the standard x of the deuteron target, support [0,1];
 * - \f$ x = 2 x_d = Q^2/(P_d\cdot q) \f$, the rescaled x, support [0,2];
 * - \f$ x_n = x/(2-\alpha) = Q^2/(2 p_n\cdot q) \f$, the x of the struck nucleon (\f$ \alpha = \alpha_p \f$ or \f$ \alpha_s \f$ of the spectator).
 * The structure functions of the nucleon (F1, F2, g1, g1+g2) are functions of x_n.
 * calc_dsigma_unpol takes the rescaled x (from its definition of y: \f$ x y = 2Q^2/(s-M_d^2) \f$ gives \f$ x = Q^2/(P_d\cdot q) \f$).
 * For calc_Double_Asymm see the remark there.
 */
class Poldeut{
  
public:
    
    /*! Constructor
   * \param wfname Deuteron wave function name, see Deuteron constructor for possibilities ["AV18", "Paris", etc.]
   * \param strucname which structure function parametrization ["CB"=Christy-Bosted (SLAC above W^2 = 9 GeV^2), "SLAC", "Alekhin", or any other name of NuclStructure: "CTEQ", "MSTW", "LHAPDF:<set>", combinations such as "CB+LHAPDF:CT18LO@4"], see NuclStructure 
   */
  Poldeut(std::string wfname, std::string strucname);
  ~Poldeut(); /*!< Destructor */
  Poldeut(const Poldeut&); /*!< Copy Constructor */
  Poldeut& operator=(const Poldeut&); /*!< assignment operator */
  
  void set_S(bool s){ s_wave=s;} /*!< setter for to include s_wave or not */
  void set_D(bool d){ d_wave=d;} /*!< setter for to include d_wave or not */
  void set_melosh(bool m) {melosh=m;} /*!< setter for to include melosh rotation or not */

   /*! calculate the asymmetry F_LSL/(F_T+epsilon F_L), collinear frame, deuteron rest frame
   * \param x [] Bjorken x defined as 2Q^2/(P_d*q)
   * \param Q2 [MeV^2] minus virtual photon fourmomentum squared
   * \param y [] (Pd*q)/(Pd*l_in) kinematical variable
   * \param alpha_s [] lightcone momentum fraction defined as 2p_s^+/p_d^+
   * \param pt [MeV] perp momentum of the tagged nucleon
   * \param proton struck nucleon is proton [1] or neutron [0]
   * \param[out] F_LSL structure function for pol electron and long polarized target that has no phi dep.
   * \param[out] F_U F_U,T+epsilon F_U,L 
   * \remark **Convention of x to be confirmed by the author.** The function sets \f$ \nu = 2Q^2/(M_d x) \f$ in the deuteron rest frame, so
   * its x is \f$ 2Q^2/(M_d\nu) = 4 x_d \f$ (twice the rescaled x of the class description), and the x_n that it computes from
   * the on-shell momenta, and uses for F1, F2, g1 and g1+g2, is \f$ x/(2(2-\alpha_s)) \f$. For x = 0.3, alpha_s = 1.02 it gives
   * x_n = 0.153; with x the rescaled x it would be 0.306. See the ROADMAP.
   */
  void calc_Double_Asymm(double x, double Q2, double y, double alpha_s, double pt, bool proton, double &F_LSL, double &F_U);


/**
 * @brief calculates the unpolarized cross section for spectator tagging dsigma/[dalpha_p dt' dQ^2 dx]
 * 
 * @param x Bjorken x
 * @param Q2 [MeV^2] photon virtuality
 * @param s [MeV^2] COM energy
 * @param alpha_p spectator proton lightfront momentum fraction
 * @param tprime  [MeV^2] tprime variable
 * @param proton  *struck* nucleon is proton[1] or neutron[0]
 * @return double [nb/GeV^4] fourfold (integrated over spectator nucleon phi, scattered electron phi) differential cross section
 */
double calc_dsigma_unpol(const double x, const double Q2, const double s, const double alpha_p, const double tprime, bool proton);

/**
 * @brief compare the nuclear densitiy ratio entering in the Azz asymmetry, between lightcone expression and its nonrelativistic reduction
 * 
 * @param[out] lfratio ''exact'' lightfront expression
 * @param[out] nrratio nonrelativistic reduction
 * @param alpha_p [] detected spectator lf +momentum fraction
 * @param pt  [MeV] detected spectator perp momentum
 */
  void Tensor_Compare_nonrel(double &lfratio, double &nrratio, double alpha_p, double pt);


  /**
   * @brief calculate lf deuteron densities along Weiss/Cosyn PRC 2020 and deuteron IA paper
   * 
   * @param alpha_p [] lc mom fraction
   * @param pt [MeV] transverse spectator momentum
   * @param[out] S_L [MeV-2] unpol nucleon lf distribution for deuteron longitduinal polarized lambda +1
   * @param[out] S_T [MeV-2] unpol nucleon lf distribution for deuteron transverse polarized along x-axis
   * @param[out] deltaS_L [MeV-2] helicity nucleon lf distribution for deuteron longitduinal polarized lambda +1
   * @param[out] deltaS_T [MeV-2] helicity nucleon lf distribution for deuteron transverse polarized along x-axis
   * @param[out] deltaT_S_L [MeV-2] transversity nucleon lf distribution for deuteron longitduinal polarized lambda +1
   * @param[out] deltaT_S_T [MeV-2] transversity nucleon lf distribution for deuteron transverse polarized along x-axis
   */
  void getLFdistributions(double alpha_p, double pt, double &S_L, double &S_T, double &deltaS_L, double &deltaS_T, double &deltaT_S_L, double &deltaT_S_T);

  /**
   * @brief calculate lf deuteron densities along new deuteron 2024 paper
   * 
   * @param alpha_p [] lc mom fraction
   * @param pt [MeV] transverse spectator momentum
   * @param[out] P_U [MeV-2] unpolarized (4.18)
   * @param[out] P_TLL [MeV-2] tensor TLL (4.19a) sqrt factors not included!!!!
   * @param[out] P_TLT [MeV-2] tensor TLT (4.19b) sqrt factors not included!!!!
   * @param[out] P_TTT [MeV-2] tensor TLT (4.19c) sqrt factors not included!!!!
   * @param[out] P_SLSL [MeV-2] helicity nucleon lf distribution for deuteron longitduinal polarized lambda +1
   * @param[out] P_STSL [MeV-2] helicity nucleon lf distribution for deuteron transverse polarized along x-axis
   * @param[out] P_SLST [MeV-2] transversity nucleon lf distribution for deuteron longitduinal polarized lambda +1
   * @param[out] P_STST_par [MeV-2] transversity nucleon lf distribution for deuteron transverse polarized along x-axis
   * @param[out] P_STST_perp [MeV-2] transversity nucleon lf distribution for deuteron transverse polarized along y-axis
   */
  void getLFdistributions_new(double alpha_p, double pt, double &P_U, double &P_TLL, double &P_TLT, double &P_TTT, 
                        double &P_SLSL, double &P_STSL, double &P_SLST, double &P_STST_par, double &P_STST_perp);



private:
  std::string strucname; /*!< structure function parametrization */
  std::string wfname; /*!< name of deuteron wf parametrization, see Deuteron for possibilities */
  Deuteron::Wavefunction *wfref; /*!< contains instance of deuteron wave function*/
  InterpolatingWavefunction wf; /*!< array of the wave function that gets interpolated */
  bool s_wave; /*!< include deuteron s wave */
  bool d_wave; /*!< include deuteron d wave */
  bool melosh; /*!< include effect of melosh rotation */
  
  
  /*! get lightcone densities that enter in the structure functions (melosh rotation not included here!!)
   * We do include the factors E_k/alpha_i^2 here for convenience
   * \param knorm [MeV] norm of the relative 3-momentum entering in the lc density
   * \param ktheta [rad] angle theta of the relative 3-momentum with the spin quantization axis
   * \param[out] rhou [MeV-3] unpolarized lightcone deuteron density (Eq C.1)
   * \param[out] rho_l_z [MeV-3] polarized lightcone deuteron density (Eq C.4)
   * \param[out] rho_l_x [MeV-3] polarized lightcone deuteron density (Eq C.5)
   * \param[out] rho_tensor_u [MeV-3] tensor polarized lightcone density (Eq C.16)
  */
  void getDensities(double knorm, double ktheta, double &rhou, double &rho_l_z, double &rho_l_x, double &rho_tensor_u);
  


  /*! obtain deuteron radial s_wave (normalized as int k^2 dk U(k)^2=1) 
   * \param k [MeV] relative momentum
   * \return [MeV^-3/2] radial s-wave U(k)
   */
  double getU(double k){ return (s_wave? wf.GetUp(k):0.);}
  /*! obtain deuteron radial d_wave (normalized as int k^2 dk W(k)^2=1)
   * \param k [MeV] relative momentum
   * \return [MeV^-3/2] radial d-wave W(k)
   */
  double getW(double k){ return (d_wave? wf.GetWp(k):0.);}
  /*! carries out the melosh rotation for the lightcone densities
   * \param k_perp [MeV] x-component of the relative lightcone momentum
   * \param k_plus [MeV} +-component of the relative lightcone momentum
   * \param Ek [MeV] on-shell energy of nucleon with relative lightcone three-momentum 
   * \param[out] rho_l_z [MeV^-3] Melosh rotated polarized lightcone deuteron density (Eq 3.18)
   * \param[out] rho_l_x [MeV^-3] Melosh rotated polarized lightcone deuteron density (Eq 3.19)
   */ 
  void Melosh_rot(double k_perp, double k_plus, double Ek, double &rho_l_z, double &rho_l_x); 
  

};

}  // namespace nucqcd

/*! @} */
#endif 