/*! \file NuclStructure.hpp 
 * \brief Contains declaration of class NuclStructure: nucleon structure functions at fixed (possibly off-shell) kinematics
 * \author Wim Cosyn
 * \date 29/08/2012
 * 
 * \addtogroup ToolsStructureFunctions
 * @{
 */
#ifndef NUCLSTRUCTURE_HPP
#define NUCLSTRUCTURE_HPP

#include <Tools/StructureFunctions/NucleonStructure.hpp>

#include <cmath>
#include <string>

namespace nucqcd {


/*! \brief Nucleon structure functions at fixed kinematics (Q^2, x and W^2, which may be off-shell)
 *
 * A thin wrapper around NucleonStructure: it stores the kinematics and the parametrization, and
 * evaluates them with NucleonStructure::getF_xQW, so the parametrizations are implemented once.
 * x and W^2 can be independent (off-shell nucleons in DeuteronStructure): Christy-Bosted and SLAC
 * use W^2, the others x.
 *
 * \note "CB" here means Christy-Bosted up to W^2 = 9 GeV^2 (W = 3 GeV) and SLAC (Bodek) above: the
 * NucleonStructure combination "CB+SLAC@9". NucleonStructure's own "CB" does not switch (it is used up
 * to W^2 = 25 GeV^2 and throws std::out_of_range above), so "CB" through this class and through
 * NucleonStructure differ above W^2 = 9 GeV^2. Until 2026-11 the switch was a rename in the constructor
 * (getName() then returned "SLAC", and DeuteronStructure compared names); getName() now returns the name
 * that was given, and isF2Fit() tells whether SLAC is used. Until 2026-11 this class also had its own
 * copy of the parametrizations; F1 for SLAC and CTEQ was then infinite, it is now the value of
 * NucleonStructure (from F2 with R1998).
 */
class NuclStructure{
  
public:
  /*! Constructor
   * \param proton proton [1] or neutron [0]
   * \param var1 first variable, see below
   * \param var2 second variable, see below
   * \param switchvar Which input variables? Possibilities: <BR>
   * [0]: var1 is Q2 [MeV^2] and var2 is Bjorken x [] <BR>
   * [1]: var1 is Q2 [MeV^2] and var2 is W^2 [MeV^2] <BR>
   * [2]: var1 is Bjorken x [] and var2 is W^2 [MeV^2] <BR>
   * (the third variable follows from the on-shell relation W^2 = Q^2(1/x-1) + M^2)
   * \param name Name of the parametrization, see NucleonStructure: "CB" (Christy & Bosted; above
   * W^2 = 9 GeV^2 SLAC, see the class description), "SLAC", "Alekhin", "CTEQ", "HMRS", "MSTW",
   * "LHAPDF:<set>", or a combination such as "CB+LHAPDF:CT18LO@4"
   */
  NuclStructure(const bool proton, double var1, double var2, int switchvar, std::string name);
  /*! Constructor with independent kinematics (off-shell)
   * \param proton proton [1] or neutron [0]
   * \param Q2in [MeV^2] Q^2 of the virtual photon
   * \param xin [] Bjorken x
   * \param Wsqin [MeV^2] invariant mass squared W^2
   * \param name Name of the parametrization, see the other constructor
   */
  NuclStructure(const bool proton, double Q2in, double xin, double Wsqin, std::string name);

  /*! Returns the F1 and F2 structure functions */
  void getF(double &F1, double &F2);
  double getF1(); /*!< returns the F1 structure function */
  double getF2(); /*!< returns the F2 structure function */
  const std::string getName() const{return name;} /*!< returns the name of the chosen parametrization, as given */
  /*! whether the parametrization used at these kinematics is a fit of F2 only (SLAC), see
   * NucleonStructure::isF2Fit; DeuteronStructure then builds F1 from F2 itself */
  bool isF2Fit() const{return structure.isF2Fit(Wsq);}
  double getW(){return sqrt(Wsq);} /*!< [MeV] returns the invariant mass of X*/
  bool getProton() const{return proton;} ///< structure functions of the proton (true) or the neutron (false)
  
  /*! g1 from the grsv2000 parametrization, see NucleonStructure::getG1_grsv2000
   * \param proton 1=proton 0=neutron \param x Bjorken x \param Q2 [MeV^2] \return g1 */
  static double getG1_grsv2000(const bool proton, double x, double Q2){ return NucleonStructure::getG1_grsv2000(proton,x,Q2); }
  /*! R = sigma_L/sigma_T, 1990 SLAC fit, see NucleonStructure::getr1990
   * \param x Bjorken x \param Q2 [MeV^2] \return R */
  static double getr1990(double x, double Q2){ return NucleonStructure::getr1990(x,Q2); }
  /*! R = sigma_L/sigma_T, 1998 SLAC fit, see NucleonStructure::getr1998
   * \param x Bjorken x \param Q2 [MeV^2] \return R */
  static double getr1998(double x, double Q2){ return NucleonStructure::getr1998(x,Q2); }
  /*! g1+g2 from grsv2000 with the Wandzura-Wilczek relation, see NucleonStructure::getG1plusg2_grsv2000
   * \param proton 1=proton 0=neutron \param x Bjorken x \param Q2 [MeV^2] \return g1+g2 */
  static double getG1plusg2_grsv2000(const bool proton, double x, double Q2){ return NucleonStructure::getG1plusg2_grsv2000(proton,x,Q2); }
  
private:
  std::string name; /*!< name of the parametrization */
  bool proton; /*!< proton [1] or neutron [0] structure functions */
  double mass; /*!< [MeV] nucleon mass */
  double x; /*!< Bjorken x */
  double Q2; /*!< [MeV^2] Q^2 of the virtual photon */
  double Wsq; /*!< [MeV^2] invariant mass squared W^2 */
  NucleonStructure structure; /*!< the parametrization */
};

}  // namespace nucqcd

/*! @} */
#endif
