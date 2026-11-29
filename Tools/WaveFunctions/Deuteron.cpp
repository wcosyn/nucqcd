/*
 * Deuteron.cpp
 *
 * Author: Pieter Vancraeyveld (pieter.vancraeyveld@ugent.be)
 *
 * Work started on: February,5 2009
 *
 */



#include <Tools/WaveFunctions/Deuteron.hpp>
#include <Tools/Core/ErrorMessage.hpp>
#include <Tools/WaveFunctions/YukawaWavefunction.hpp>
#include <Tools/WaveFunctions/GrossWavefunction.hpp>
#include <Tools/WaveFunctions/CstWavefunction.hpp>
#include <Tools/WaveFunctions/InterpolatingWavefunction.hpp>
// #include "TStrangePolarization.h"
//#include <Tools/Kinematics/Kinematics2to3.hpp>
//#include <numtoa.h>
#include <cstring>
#include <iostream>
#include <cassert>
#include <Tools/Core/Vector3.hpp>
#include <Tools/Core/LorentzVector.hpp>
#include <Tools/Core/Rotation.hpp>
#include <Tools/Core/constants.hpp>
#include <Tools/Core/StringUtil.hpp>
#include <gsl/gsl_sf_coupling.h>
#include <gsl/gsl_sf_legendre.h>
#include <cmath>
#include <cstdlib>

namespace nucqcd {




using std::cout; using std::cerr; using std::strcmp;
using std::complex;

///////////////////////////////////////////////////////////////////////////
//                                                                       //
// Deuteron                                                             //
//                                                                       //
// Namespace for deuteron related functionality                          //
//                                                                       //
///////////////////////////////////////////////////////////////////////////


///////////////////////////////////////////////////////////////////////////
//                                                                       //
// Deuteron::Wavefunction                                               //
//                                                                       //
// This class represents a generic deuteron wavefunction in strangecalc. //
//                                                                       //
// Different wavefunctions have different implementations. Wavefunction //
// deals with this by owning a concrete instance of the                  //
// WavefunctionImplementation interface.                                //
//                                                                       //
// For safety reasons, users are not allowed to create a wavefunction    //
// of their own 'in code'. Therefore all meaningful constructors are     //
// hidden. The named constructors are the only way of creating a         //
// Wavefunction.                                                        //
//                                                                       //
// The deuteron with fourvector                                          
// BEGIN_LATEX
// p_{D} = (M_{D}, #vec{p}_{D} )
// END_LATEX
// is composed of two nucleons, labeled 1 and 2.
// We define
// BEGIN_LATEX
// p = #frac{p_{1}-p_{2}}{2}
// p_{D} = p_{1}+p_{2}
// END_LATEX
// and
// BEGIN_LATEX
// p_{1} = #frac{p_{D}}{2} + p
// p_{2} = #frac{p_{D}}{2} - p
// END_LATEX
//
// Unless explicitely specified, we evaluate the deuteron state in its
// restframe.
//                                                                       //
///////////////////////////////////////////////////////////////////////////


//_____________________________________________________________________
const double Deuteron::Wavefunction::kMd = 1877.05;

//_____________________________________________________________________
Deuteron::Wavefunction::Wavefunction(const std::string& name)
  : fName(name), fRelativistic(0), fImplementation(0), yukawa(0)
{
  // Default constructor is private
  // User are only allowed to use named constructors
}

//_____________________________________________________________________

//_____________________________________________________________________
Deuteron::Wavefunction::Wavefunction(const Wavefunction& rhs)
  : fName(rhs.fName), fRelativistic(rhs.fRelativistic), fImplementation(0), yukawa(rhs.yukawa)
{
  // Copy constructor

  fImplementation = rhs.fImplementation->Clone();
}

//_____________________________________________________________________
Deuteron::Wavefunction& Deuteron::Wavefunction::operator=(const Wavefunction& rhs)
{
  // Assignment

  if( this!=&rhs ) { // avoid self-assignment
    fName=rhs.fName;
    fRelativistic = rhs.fRelativistic;
    yukawa=rhs.yukawa;
    delete fImplementation;
    fImplementation = rhs.fImplementation->Clone();
  }

  return *this;
}

//_____________________________________________________________________
Deuteron::Wavefunction::~Wavefunction()
{
  // Destructor

  delete fImplementation;
}

//_____________________________________________________________________
Deuteron::Wavefunction* Deuteron::Wavefunction::CreateWavefunction(const std::string& name)
{
  // known types are listed in WaveFunctionModels.hpp (DeuteronModel); an unknown name throws there
  return CreateWavefunction(parse_deuteron_model(name));
}

//_____________________________________________________________________
Deuteron::Wavefunction* Deuteron::Wavefunction::CreateWavefunction(DeuteronModel model)
{
  switch(model) {
    case DeuteronModel::CDBonn:    return CreateCDBonnWavefunction();
    case DeuteronModel::CDBonn87:  return CreateCDBonn87Wavefunction();
    case DeuteronModel::Paris:     return CreateParisWavefunction();
    case DeuteronModel::AV18:      return CreateAV18Wavefunction();
    case DeuteronModel::AV18b:     return CreateAV18bWavefunction();
    case DeuteronModel::Nijmegen3: return CreateNijmegenWavefunction();
    case DeuteronModel::GrossIIb:  return CreateGrossIIbWavefunction();
    case DeuteronModel::GrossL4:   return CreateGrossL4Wavefunction();
    case DeuteronModel::GrossWJC1: return CreateGrossWJC1Wavefunction();
    case DeuteronModel::GrossWJC2: return CreateGrossWJC2Wavefunction();
    case DeuteronModel::Test:      return CreateTestWavefunction();
  }
  throw std::invalid_argument("Deuteron::Wavefunction::CreateWavefunction: invalid DeuteronModel");
}

//_____________________________________________________________________
FourVector<GammaStructure> Deuteron::Wavefunction::Vertex(const FourVector<double>& p2,
							   const FourVector<double>& pD) const
{
  // The covariant Blankenbecler and Cook vertex with particle 2 (4momentum p2) on-mass shell:
  // BEGIN_LATEX
  // #Gamma = F_{1} #gamma - #frac{F_{2}}{M_{N}} p - #frac{M_{N}-#gamma.p_{1}}{M_{N}} #left( F_{3} #gamma - #frac{F_{4}}{M_{N}} p #right).
  // END_LATEX
  // with BEGIN_LATEX p=#frac{p_{D}}{2}-p_{2} END_LATEX.
  //
  // The scalar form factors of the vertex are linked to the radial wave functions. See Eq.(46) in PRD 20(1979)2361.

  static double mass = (nucqcd::mass_p + nucqcd::mass_n)/2.; // average nucleon mass

  // momentum 4vector of particle 1
  FourVector<double> p1 = pD - p2;

  // relative momentum 4vector
  FourVector<double> p4vect = pD*(1./2.) - p2;

  // To find the scalar form factors we need the relative momentum and energy
  // in the rest frame of the deuteron.
  double ep;
  double p;
  if( (std::abs(pD[1])<nucqcd::strange_underflow) && (std::abs(pD[2])<nucqcd::strange_underflow) && (std::abs(pD[3])<nucqcd::strange_underflow) ) {
    // We are in the rest frame
    ep = p2[0];
    p = std::sqrt( p2[1]*p2[1] + p2[2]*p2[2] + p2[3]*p2[3] );
  } else {
    nucqcd::LorentzRotation boost(-pD[1]/pD[0],-pD[2]/pD[0],-pD[3]/pD[0]);
    FourVector<double> p2CM = boost*p2;
    ep = p2CM[0];
    p = std::sqrt( p2CM[1]*p2CM[1] + p2CM[2]*p2CM[2] + p2CM[3]*p2CM[3] );
  }

  // vertex form factors: (46) in PRD 20(1979)2361.
  double f1 = nucqcd::pi*std::sqrt(2.*kMd)*(2*ep-kMd)
    * ( GetUp(p) - GetWp(p)/std::sqrt(2.) + mass/p*std::sqrt(3./2.)*GetVTp(p) );

  double f2 = nucqcd::pi*std::sqrt(2.*kMd)*(2*ep-kMd)
    * ( mass/(ep+mass)*GetUp(p) + mass*(2*ep+mass)/std::sqrt(2.)/p/p*GetWp(p)
  	+ mass/p*std::sqrt(3./2.)*GetVTp(p) );

  double f3 = nucqcd::pi*std::sqrt(2.*kMd)*ep*mass/p*std::sqrt(3./2.)*GetVTp(p);

  double f4 = -nucqcd::pi*std::sqrt(2.*kMd)*mass*mass/kMd
    * ( (2*ep-kMd)*(GetUp(p)/(ep+mass) - (ep+2.*mass)/std::sqrt(2.)/p/p*GetWp(p))
  	+ kMd*std::sqrt(3.)/p*GetVSp(p) );

  static GammaStructure unity(1.); // unit 4x4 matrix

  // vertex: 
  return ( f1*GMU
  	   - (f2/mass*p4vect)*unity
  	   - (unity - (p1*(1./mass))*GMU) * (f3*GMU - (f4/mass*p4vect)*unity) );
}

//_____________________________________________________________________
complex<double> Deuteron::Wavefunction::SphericalHarmonic(unsigned int l, int m,
						 double theta, double phi)
{
  // Compute the (normalized) spherical harmonic:
  // BEGIN_LATEX
  // Y_{lm}(#theta,#phi) = #sqrt{#frac{(2l+1)}{4#pi}#frac{(l-m)!}{(l+m)!}} P_{l}^{m}(cos#theta)e^{im#phi}
  // END_LATEX
  // with l>=0 and |m|<=l
  //
  // The Condon-Shortley phase convention is used.
 
  // first calculate Y_{l|m}}(theta,phi=0)
  double Ylm = gsl_sf_legendre_sphPlm(l,std::abs(m),std::cos(theta));
  
  // (-1)^m when m is negative
  if( m<0 ) Ylm *= (1+2*(m%2));
      
  // Add the phi-dependent phase before returning
  return Ylm * exp(complex<double>(0,m*phi));
}

complex<double> Deuteron::Wavefunction::SphericalHarmonicCos(unsigned int l, int m,
						 double costheta, double phi)
{
  // Compute the (normalized) spherical harmonic:
  // BEGIN_LATEX
  // Y_{lm}(#theta,#phi) = #sqrt{#frac{(2l+1)}{4#pi}#frac{(l-m)!}{(l+m)!}} P_{l}^{m}(cos#theta)e^{im#phi}
  // END_LATEX
  // with l>=0 and |m|<=l
  //
  // The Condon-Shortley phase convention is used.
 
  // first calculate Y_{l|m}}(theta,phi=0)
  double Ylm = gsl_sf_legendre_sphPlm(l,abs(m),costheta);
  
  // (-1)^m when m is negative
  if( m<0 ) Ylm *= (1+2*(m%2));
      
  // Add the phi-dependent phase before returning
  return Ylm * exp(complex<double>(0,m*phi));
}

//_____________________________________________________________________
double Deuteron::Wavefunction::ClebschGordan(int two_j1,int two_m1,int two_j2, 
					      int two_m2,int two_j, int two_m)
{
  // Compute the Clebsch-Gordan coefficient: 
  // BEGIN_LATEX
  // < j_{1}m_{1} j_{2}m_{2} | jm >
  // END_LATEX
  // The Condon-Shortley phase convention is used.
  //
  // The arguments are the j_i and m_i multiplied by two.
  
  return gsl_sf_coupling_3j(two_j1,two_j2,two_j,two_m1,two_m2,-two_m)
    * std::pow(-1.,(two_j1-two_j2+two_m)/2.)
    * std::sqrt(two_j+1.);
}

//_____________________________________________________________________
complex<double> Deuteron::Wavefunction::DeuteronPState(int deuteronPol, int nucleon2Pol,
						       int nucleon1Pol, 
						       const nucqcd::Vector3& p) const
{
  // Calculate the state of a deuteron in momentum space. 
  // deuteronPol is the deuteron polarization (times two)
  // nucleon1pol fixes the polarization of the first nucleon (the one that interacts with the photon). (times two)
  //nucleon2pol fixes spectator nucleon polarization (times two)
  
  // The Dnp vertex matrix element is
  // BEGIN_LATEX
  // #frac{1}{2E_{1}} #bar{u}(p_{2},m_{2})u(#dot{p}_{1},m_{1})#Gamma_{#mu}#phi^{#mu}_{D}(m_{D})
  // = #sum_{L} u_{L}(|#vec{p}_{1}|) #sum_{m_{L},m_{S}} <Lm_{L}Sm_{S}|1m_{D}><#frac{1}{2}m_{1}#frac{1}{2} m_{2}|1m_{S}> Y_{Lm_{L}}(#hat{p}_{1})
  // END_LATEX
  // with BEGIN_LATEX #dot{p}_{1} = ( #sqrt{#vec{p}_{1}^{2}+M_{1}^{2}},#vec{p}_{1}) END_LATEX the on-shell 4-momentum of particle 1.
  // The labelling particle 1 and 2 is arbitrary in the non-relativistic case (You can do the math).
//   if(IsRelativistic()) {
//     cerr << "ERROR in Deuteron::Wavefunction::DeuteronPState(Spinor::Polarization&,"
// 	 << " nucqcd::Vector3&&): "
// 	 << "has no meaning for relativistic wave functions.\n";
//     exit(1);
//   }

  
  complex<double> state=0.;
// L=2, mL=mD-mS, S=1, mS=m1+m2
  for(int mS=-1; mS<=1; ++mS)
    state -=
      ClebschGordan(4,deuteronPol-mS*2,2,mS*2,2,deuteronPol)
      *ClebschGordan(1,nucleon1Pol,1,nucleon2Pol,2,mS*2)
      *SphericalHarmonicCos(2,deuteronPol/2-mS,p.CosTheta(),p.Phi());
  state*=Radial_p(2,p.Mag());
  // L=0, mL=0, S=1, mS=mD
  state += 
    ClebschGordan(0,0,2,deuteronPol,2,deuteronPol)
    *ClebschGordan(1,nucleon1Pol,1,nucleon2Pol,2,deuteronPol)
    *SphericalHarmonicCos(0,0,p.CosTheta(),p.Phi())
    *Radial_p(0,p.Mag());

  return state;
}
//_____________________________________________________________________
complex<double> Deuteron::Wavefunction::DeuteronPState(int deuteronPol, int nucleon2Pol,
						       int nucleon1Pol, 
						       const FourVector<double>& p1) const
{
  // See Deuteron::Wavefunction::DeuteronPState for more info.
  return DeuteronPState(deuteronPol,nucleon2Pol,nucleon1Pol,nucqcd::Vector3(p1[1],p1[2],p1[3]));    
}
//_____________________________________________________________________
complex<double> Deuteron::Wavefunction::DeuteronPState(int deuteronPol, int nucleon2Pol,
						       int nucleon1Pol, 
						       const nucqcd::LorentzVector& p1) const
{
  // See Deuteron::Wavefunction::DeuteronPState for more info.
  return DeuteronPState(deuteronPol,nucleon2Pol,nucleon1Pol,nucqcd::Vector3(p1.X(),p1.Y(),p1.Z()));    
}
//_____________________________________________________________________
// complex<double> Deuteron::Wavefunction::DeuteronPState(const TStrangePolarization& pol,
// 						       const Spinor::Polarization& pol1, 
// 						       const nucqcd::Vector3& p) const
// {
//   // Calculate the state of a deuteron in momentum space. 
//   // The polarization state of reaction is given by pol. pol1 fixes the polarization
//   // of the first nucleon (the one that interacts with the photon).
// 
//   return DeuteronPState(pol.Deuteron(),pol.Nucleon(),pol1,p);
// }
// 
// //_____________________________________________________________________
// complex<double> Deuteron::Wavefunction::DeuteronPState(const TStrangePolarization& pol,
// 						       const Spinor::Polarization& pol1, 
// 						       const FourVector<double>& p1) const
// {
//   // See Deuteron::Wavefunction::DeuteronPState for more info.
//   return DeuteronPState(pol.Deuteron(),pol.Nucleon(),pol1,nucqcd::Vector3(p1[1],p1[2],p1[3]));  
// }
// //_____________________________________________________________________
// complex<double> Deuteron::Wavefunction::DeuteronPState(const TStrangePolarization& pol,
// 						       const Spinor::Polarization& pol1, 
// 						       const nucqcd::LorentzVector& p1) const
// {
//   // See Deuteron::Wavefunction::DeuteronPState for more info.
//   return DeuteronPState(pol.Deuteron(),pol.Nucleon(),pol1,nucqcd::Vector3(p1.X(),p1.Y(),p1.Z()));
// }

//_____________________________________________________________________
complex<double> Deuteron::Wavefunction::DeuteronPStateOff(int deuteronPol, int nucleon2Pol,
						       int nucleon1Pol, 
						       const nucqcd::Vector3& p) const
{
  // Calculate the state of a deuteron in momentum space. 
  // deuteronPol is the deuteron polarization (times two)
  // nucleon1pol fixes the polarization of the first nucleon (the one that interacts with the photon). (times two)
  //nucleon2pol fixes spectator nucleon polarization (times two)
  
  // The Dnp vertex matrix element is
  // BEGIN_LATEX
  // #frac{1}{2E_{1}} #bar{u}(p_{2},m_{2})u(#dot{p}_{1},m_{1})#Gamma_{#mu}#phi^{#mu}_{D}(m_{D})
  // = #sum_{L} u_{L}(|#vec{p}_{1}|) #sum_{m_{L},m_{S}} <Lm_{L}Sm_{S}|1m_{D}><#frac{1}{2}m_{1}#frac{1}{2} m_{2}|1m_{S}> Y_{Lm_{L}}(#hat{p}_{1})
  // END_LATEX
  // with BEGIN_LATEX #dot{p}_{1} = ( #sqrt{#vec{p}_{1}^{2}+M_{1}^{2}},#vec{p}_{1}) END_LATEX the on-shell 4-momentum of particle 1.
  // The labelling particle 1 and 2 is arbitrary in the non-relativistic case (You can do the math).
  if(IsRelativistic()) {
    throw std::invalid_argument(nucqcd::ErrorMessage() << "ERROR in Deuteron::Wavefunction::DeuteronPState(Spinor::Polarization&,"
	 << " nucqcd::Vector3&&): "
	 << "has no meaning for relativistic wave functions.");
  }
  if(abs(p.Z())<1.E-09) return 0.;
  
  complex<double> state=0.;

  // L=0, mL=0, S=1, mS=mD
  state += 
    ClebschGordan(0,0,2,deuteronPol,2,deuteronPol)
    *ClebschGordan(1,nucleon1Pol,1,nucleon2Pol,2,deuteronPol)
    *SphericalHarmonicCos(0,0,p.CosTheta(),p.Phi())
    *GetUpoff(p);

  double Wpoff2=  GetWpoff2(p.Perp2());
  double Wpoff1=  GetWpoff1(p);  
  // L=2, mL=mD-mS, S=1, mS=m1+m2
  for(int mS=-1; mS<=1; ++mS)
    state -=
      ClebschGordan(4,deuteronPol-mS*2,2,mS*2,2,deuteronPol)
      *ClebschGordan(1,nucleon1Pol,1,nucleon2Pol,2,mS*2)
      *(SphericalHarmonicCos(2,deuteronPol/2-mS,p.CosTheta(),p.Phi())
      *(Wpoff1+p.Perp2()/(p.Z()*p.Z())*Wpoff2)
      -SphericalHarmonicCos(2,deuteronPol/2-mS,0.,p.Phi())
      *p.Perp2()/(p.Z()*p.Z())*Wpoff2);
      
  //cout << GetUpoff(p)*p.Z()/nucqcd::hbarc*sqrt(1.E09) << " " << GetWpoff1(p)*p.Z()/nucqcd::hbarc*sqrt(1.E09)  << " " << GetWpoff1(p)*p.Z()/nucqcd::hbarc*sqrt(1.E09)
      
  return -nucqcd::i_unit*p.Z()/nucqcd::hbarc*state;
}
//_____________________________________________________________________
complex<double> Deuteron::Wavefunction::DeuteronPStateOff(int deuteronPol, int nucleon2Pol,
						       int nucleon1Pol, 
						       const FourVector<double>& p1) const
{
  // See Deuteron::Wavefunction::DeuteronPState for more info.
  return DeuteronPStateOff(deuteronPol,nucleon2Pol,nucleon1Pol,nucqcd::Vector3(p1[1],p1[2],p1[3]));    
}
//_____________________________________________________________________
complex<double> Deuteron::Wavefunction::DeuteronPStateOff(int deuteronPol, int nucleon2Pol,
						       int nucleon1Pol, 
						       const nucqcd::LorentzVector& p1) const
{
  // See Deuteron::Wavefunction::DeuteronPState for more info.
  return DeuteronPState(deuteronPol,nucleon2Pol,nucleon1Pol,nucqcd::Vector3(p1.X(),p1.Y(),p1.Z()));    
}

//_____________________________________________________________________
complex<double> Deuteron::Wavefunction::DeuteronRState(int deuteronPol, int nucleon2Pol,
						       int nucleon1Pol, 
						       const nucqcd::Vector3& r) const
{
  // Calculate the state of a deuteron in coordinate space. 
  // deuteronPol is the deuteron polarization (times two)
  // nucleon1pol fixes the polarization of the first nucleon (the one that interacts with the photon). (times two)
  //nucleon2pol fixes spectator nucleon polarization (times two)
  
  if(IsRelativistic()) {
    throw std::invalid_argument(nucqcd::ErrorMessage() << "ERROR in Deuteron::Wavefunction::DeuteronRState(Spinor::Polarization&,"
	 << " nucqcd::Vector3&&): "
	 << "has no meaning for relativistic wave functions.");
  }

  
  complex<double> state=0.;

  // L=0, mL=0, S=1, mS=mD
  state += 
    ClebschGordan(0,0,2,deuteronPol,2,deuteronPol)
    *ClebschGordan(1,nucleon1Pol,1,nucleon2Pol,2,deuteronPol)
    *SphericalHarmonic(0,0,r.Theta(),r.Phi())
    *Radial_r(0,r.Mag());

  // L=2, mL=mD-mS, S=1, mS=m1+m2
//   for(int mS=-1; mS<=1; ++mS)
    state +=
      ClebschGordan(4,deuteronPol-nucleon1Pol-nucleon2Pol,2,nucleon1Pol+nucleon2Pol,2,deuteronPol)
      *ClebschGordan(1,nucleon1Pol,1,nucleon2Pol,2,nucleon1Pol+nucleon2Pol)
      *SphericalHarmonic(2,(deuteronPol-nucleon1Pol-nucleon2Pol)/2,r.Theta(),r.Phi())
      *Radial_r(2,r.Mag());
  
  return state;
}
//_____________________________________________________________________
complex<double> Deuteron::Wavefunction::DeuteronRState(int deuteronPol, int nucleon2Pol,
						       int nucleon1Pol, 
						       const FourVector<double>& r1) const
{
  // See Deuteron::Wavefunction::DeuteronRState for more info.
  return DeuteronRState(deuteronPol,nucleon2Pol,nucleon1Pol,nucqcd::Vector3(r1[1],r1[2],r1[3]));    
}
//_____________________________________________________________________
complex<double> Deuteron::Wavefunction::DeuteronRState(int deuteronPol, int nucleon2Pol,
						       int nucleon1Pol, 
						       const nucqcd::LorentzVector& r1) const
{
  // See Deuteron::Wavefunction::DeuteronRState for more info.
  return DeuteronRState(deuteronPol,nucleon2Pol,nucleon1Pol,nucqcd::Vector3(r1.X(),r1.Y(),r1.Z()));    
}
//_____________________________________________________________________
/*complex<double> Deuteron::Wavefunction::DeuteronRState(const TStrangePolarization& pol,
						       const Spinor::Polarization& pol1, 
						       const nucqcd::Vector3& r) const
{
  // Calculate the state of a deuteron in momentum space. 
  // The polarization state of reaction is given by pol. pol1 fixes the polarization
  // of the first nucleon (the one that interacts with the photon).

  return DeuteronRState(pol.Deuteron(),pol.Nucleon(),pol1,r);
}

//_____________________________________________________________________
complex<double> Deuteron::Wavefunction::DeuteronRState(const TStrangePolarization& pol,
						       const Spinor::Polarization& pol1, 
						       const FourVector<double>& r1) const
{
  // See Deuteron::Wavefunction::DeuteronRState for more info.
  return DeuteronRState(pol.Deuteron(),pol.Nucleon(),pol1,nucqcd::Vector3(r1[1],r1[2],r1[3]));  
}
//_____________________________________________________________________
complex<double> Deuteron::Wavefunction::DeuteronRState(const TStrangePolarization& pol,
						       const Spinor::Polarization& pol1, 
						       const nucqcd::LorentzVector& r1) const
{
  // See Deuteron::Wavefunction::DeuteronRState for more info.
  return DeuteronRState(pol.Deuteron(),pol.Nucleon(),pol1,nucqcd::Vector3(r1.X(),r1.Y(),r1.Z()));
}*/



double Deuteron::Wavefunction::getResidu() const{
  
  if(yukawa) return dynamic_cast<YukawaWavefunction *>(fImplementation)->getResidu();
  throw std::logic_error(nucqcd::ErrorMessage() << "Deuteron::Wavefunction::getResidu: wave function " << GetName()
                         << " is not of Yukawa type, no pole residue available");
}



///////////////////////////////////////////////////////////////////////////
//                                                                       //
// Deuteron::Polarization                                               //
//                                                                       //
// Polarization state of a deuteron                                      //
//                                                                       //
///////////////////////////////////////////////////////////////////////////


//______________________________________________________________________________
Deuteron::Polarization::Polarization(double theta, double phi, int polState)
  : fTheta(theta), fPhi(phi), fPolarizationState(polState)
{
  // Constructor
  SetTheta(theta);
  SetPhi(phi);
}

//______________________________________________________________________________

//______________________________________________________________________________
Deuteron::Polarization::Polarization(const Polarization& rhs)
  : fTheta(rhs.fTheta), fPhi(rhs.fPhi), fPolarizationState(rhs.fPolarizationState)
{
  // Copy constructor
}

//______________________________________________________________________________
Deuteron::Polarization::~Polarization()
{
  // Destructor
}

//______________________________________________________________________________
Deuteron::Polarization& Deuteron::Polarization::operator=(const Polarization& rhs)
{
  // Assignment

  if( this!=&rhs) { // avoid self-assignment
    fTheta = rhs.fTheta;
    fPhi = rhs.fPhi;
    fPolarizationState = rhs.fPolarizationState;
  }

  return *this;
}

//______________________________________________________________________________
bool Deuteron::Polarization::operator==(const Polarization& rhs)
{
  // Comparison

  return 
    fabs(fTheta-rhs.fTheta)<nucqcd::strange_underflow &&
    fabs(fPhi-rhs.fPhi)<nucqcd::strange_underflow &&
    fPolarizationState==rhs.fPolarizationState;
}

//______________________________________________________________________________
void Deuteron::Polarization::SetTheta(double theta)
{
  // Set the polar angle of the spin quantization axis (in rad)

  if( theta<0. || theta>nucqcd::pi ) {
    throw std::out_of_range(nucqcd::ErrorMessage() << "ERROR in Deuteron::Polarization::SetTheta(double): "
	 << "polar angle not in range [0,pi].");
  }

  fTheta = theta;
}

//______________________________________________________________________________
void Deuteron::Polarization::SetPhi(double phi)
{
  // Set the azimuthal angle of the spin quantization axis (in rad)
  fPhi = phi;
}

//______________________________________________________________________________
void Deuteron::Polarization::SetState(int polState)
{
  // Set the polarization state = -1, 0 or +1
  if( polState>1 || polState<-1 ) {
    throw std::invalid_argument(nucqcd::ErrorMessage() << "ERROR in Deuteron::Polarization::SetState(int): "
	 << "polarization state should be -1, 0 or +1.");
  }

  fPolarizationState = polState;
}

//______________________________________________________________________________
Deuteron::Polarization& Deuteron::Polarization::operator++()
{
  // Move the polarization state one-up like this ++spinorPolarization
  if( fPolarizationState!=1 ) ++fPolarizationState;

  return *this;
}

//______________________________________________________________________________
Deuteron::Polarization& Deuteron::Polarization::operator--()
{
  // Move the polarization state one-up like this ++spinorPolarization
  if( fPolarizationState!=-1 ) --fPolarizationState;

  return *this;
}

//______________________________________________________________________________
Deuteron::Polarization::operator int() const
{
  // Cast polarization state to int: 
  // returns magnetic quantum number multiplied by two
  return fPolarizationState * 2;
}

//______________________________________________________________________________
FourVector<complex<double> > Deuteron::Polarization::GetPolarizationVector() const
{
  // Return the polarization 4-vector for the current polarization state
  // in the rest frame of the deuteron.
  
  // Pick the correct polarization vector
  if( fPolarizationState==0 ) 
    return FourVector<complex<double> >(0.,-sin(fTheta),0.,cos(fTheta));
  
  else if( fPolarizationState==1 ) 
    return FourVector<complex<double> >(0.,
 complex<double>(-cos(fPhi)*cos(fTheta)/sqrt(2.),
		 sin(fPhi)*cos(fTheta)/sqrt(2.)),
 complex<double>(-sin(fPhi)/sqrt(2.),
		 -cos(fPhi)/sqrt(2.)),
 complex<double>(-cos(fPhi)*sin(fTheta)/sqrt(2.),
		 sin(fPhi)*sin(fTheta)/sqrt(2.)));
  
  else if( fPolarizationState==-1 ) 
    return FourVector<complex<double> >(0.,
 complex<double>(cos(fPhi)*cos(fTheta)/sqrt(2.),
		 sin(fPhi)*cos(fTheta)/sqrt(2.)),
 complex<double>(sin(fPhi)/sqrt(2.),
		 -cos(fPhi)/sqrt(2.)),
 complex<double>(cos(fPhi)*sin(fTheta)/sqrt(2.),
		 sin(fPhi)*sin(fTheta)/sqrt(2.)));
  
  else {
    cerr << "ERROR in Deuteron::Polarization::GetPolarizationVector(): "
	 << "unknown polarization state.\n";
    assert(1==0);
  }

  
  return FourVector<complex<double> >();
}

}  // namespace nucqcd




