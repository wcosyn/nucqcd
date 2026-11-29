/*
 * Spinor_Helicity.cpp
 * Spinor: VSpinor, HelicitySpinor, HelicityVSpinor and the helicity transformations
 * Part of the implementation of the class(es) of Spinor.cpp, split from it in 2026-11 (the functions were moved verbatim).
 */

#include <Tools/Core/Spinor.hpp>
#include <Tools/Core/ErrorMessage.hpp>
#include <Tools/Core/LorentzQuaternion.hpp>
#include <Tools/Core/constants.hpp>
#include <Tools/Core/LorentzVector.hpp>
#include <Tools/Core/Rotation.hpp>
#include <Tools/Core/FourVector.hpp>
#include <cassert>
#include <cmath>
#include <cstdlib>
#include <climits>
#include <iostream>
#include <complex>
namespace nucqcd {
using namespace std;

//_____________________________________________________________________
VSpinor::VSpinor(const nucqcd::LorentzVector& v, double mass, const Polarization& pol, 
		   Normalization norm)
: Spinor(v.X(),v.Y(),v.Z(),mass,pol,norm,-1)
{
  // Constructor
}

//_____________________________________________________________________
VSpinor::VSpinor(const FourVector<double>& v, double mass, const Polarization& pol,
		   Normalization norm)
  : Spinor(v[1],v[2],v[3],mass,pol,norm,-1)
{
  // Constructor
}

//_____________________________________________________________________

//_____________________________________________________________________
VSpinor::VSpinor(const VSpinor& rhs)
  : Spinor(rhs)
{
  // Copy constructor
}

//_____________________________________________________________________
VSpinor::~VSpinor()
{
  // Destructor
}

//_____________________________________________________________________
VSpinor& VSpinor::operator=(const VSpinor& rhs)
{
  // Assignment
  if( this!=&rhs) { // avoid self-assignment
    Spinor::operator=(rhs);
  }

  return *this;
}

//_____________________________________________________________________
VSpinor* VSpinor::Clone() const
{
  // Virtual copy constructor
  return new VSpinor(*this);
}

///////////////////////////////////////////////////////////////////////////
//                                                                       //
// HelicitySpinor                                                       //
//                                                                       //
// Helicity spinor for positive energy on-mass shell spin-1/2 particles  //
//
//BEGIN_LATEX
//u(#vec{p},#lambda) = #sqrt{E_{p}+m}#left( #splitline{1}{2#lambda#frac{|#vec{p}|}{E_{p}+m}} #right) #chi^{#lambda},
//END_LATEX
// with BEGIN_LATEX E_{p} = #sqrt{#vec{p}^{2}+m^{2}} END_LATEX.
// See documentation of Spinor::Polarization::GetPauliSpinor for the 
// definition of the two-component spinors BEGIN_LATEX #chi^{#lambda} END_LATEX.
// The two-component spinors are calculated using the polar and azimuthal
// angles of the particle's 3-momentum.
//                                                                       //
///////////////////////////////////////////////////////////////////////////

//_____________________________________________________________________
HelicitySpinor::HelicitySpinor(const nucqcd::LorentzVector& v, double mass, 
				 const Polarization::State& polState, 
				 Normalization norm)
: Spinor(0.,0.,v.P(),mass,
	  (v.P() < nucqcd::strange_underflow) ? 
	  Spinor::Polarization(0.,0.,polState) : 
	  Spinor::Polarization(v.Theta(),v.Phi(),polState),
	  norm,1)
{
  // Constructor
  ToHelicitySpinor(polState,v.Phi());
}

//_____________________________________________________________________
HelicitySpinor::HelicitySpinor(const FourVector<double>& v, double mass, 
				 const Polarization::State& polState, 
				 Normalization norm)
  : Spinor(0.,0.,sqrt(v[1]*v[1]+v[2]*v[2]+v[3]*v[3]), mass,
	    (sqrt(v[1]*v[1]+v[2]*v[2]+v[3]*v[3]) < nucqcd::strange_underflow) ? 
	    Spinor::Polarization(0.,0.,polState) :
	    Spinor::Polarization(v.theta(),v.phi(),polState),
	    norm,1)
{
  // Constructor
  ToHelicitySpinor(polState,v.phi());
}

//_____________________________________________________________________

//_____________________________________________________________________
HelicitySpinor::HelicitySpinor(const HelicitySpinor& rhs)
  : Spinor(rhs)
{
  // Copy constructor
}

//_____________________________________________________________________
HelicitySpinor::~HelicitySpinor()
{
  // Destructor
}

//_____________________________________________________________________
HelicitySpinor& HelicitySpinor::operator=(const HelicitySpinor& rhs)
{
  // Assignment
  if( this!=&rhs) { // avoid self-assignment
    Spinor::operator=(rhs);
  }

  return *this;
}

//_____________________________________________________________________
HelicitySpinor* HelicitySpinor::Clone() const
{
  // Virtual copy constructor
  return new HelicitySpinor(*this);
}

//_____________________________________________________________________
void HelicitySpinor::ToHelicitySpinor(const Polarization::State& polState,
				       const double phi)
{
  // In HelicitySpinor's constructor we obviously make a call
  // to Spinor's constructor. This means some components of the
  // spinor are incorrect. This function takes care of this.
  
  // We have called Spinor's constructor. This means the Pauli spinors
  // have not been rotated in the correct way. We need to correct for this
  complex<double> factor;
  if( polState==Spinor::Polarization::kUp )
    factor = exp(complex<double>(0.,-phi/2.));
  else
    factor = exp(complex<double>(0.,phi/2.));
  
  for(int i=0; i<4; ++i)
    (*fComponent)(i,0) *= factor;

  // In addition some components have the wrong sign.
  if( polState==Spinor::Polarization::kUp ) {
    (*fComponent)(3,0) *= -1.;
  } else {
    (*fComponent)(2,0) *= -1.;
  }
}

///////////////////////////////////////////////////////////////////////////
//                                                                       //
// HelicityVSpinor                                                      //
//                                                                       //
// Helicity spinor for negative energy on-mass shell spin-1/2 particles  //
//
//BEGIN_LATEX
//v(#vec{p},#lambda) = #sqrt{E_{p}+m}#left( #splitline{-2#lambda#frac{|#vec{p}|}{E_{p}+m}}{1} #right) #eta^{#lambda},
//END_LATEX
// with BEGIN_LATEX E_{p} = #sqrt{#vec{p}^{2}+m^{2}} END_LATEX.
// See documentation of Spinor::Polarization::GetPauliSpinor for the 
// definition of the two-component spinors BEGIN_LATEX #eta^{#lambda} END_LATEX.
// The two-component spinors are calculated using the polar and azimuthal
// angles of the particle's 3-momentum.
//                                                                       //
///////////////////////////////////////////////////////////////////////////


//_____________________________________________________________________
HelicityVSpinor::HelicityVSpinor(const nucqcd::LorentzVector& v, double mass, 
				 const Polarization::State& polState, 
				 Normalization norm)
: Spinor(0.,0.,v.P(),mass,
	  Spinor::Polarization(v.Theta(),v.Phi(),polState),
	  norm,-1)
{
  // Constructor
  ToHelicityVSpinor(polState,v.Phi());
}

//_____________________________________________________________________
HelicityVSpinor::HelicityVSpinor(const FourVector<double>& v, double mass, 
				 const Polarization::State& polState, 
				 Normalization norm)
  : Spinor(0.,0.,sqrt(v[1]*v[1]+v[2]*v[2]+v[3]*v[3]), mass,
	    Spinor::Polarization(v.theta(),v.phi(),polState),
	    norm,-1)
{
  // Constructor
  ToHelicityVSpinor(polState,v.phi());
}

//_____________________________________________________________________

//_____________________________________________________________________
HelicityVSpinor::HelicityVSpinor(const HelicityVSpinor& rhs)
  : Spinor(rhs)
{
  // Copy constructor
}

//_____________________________________________________________________
HelicityVSpinor::~HelicityVSpinor()
{
  // Destructor
}

//_____________________________________________________________________
HelicityVSpinor& HelicityVSpinor::operator=(const HelicityVSpinor& rhs)
{
  // Assignment
  if( this!=&rhs) { // avoid self-assignment
    Spinor::operator=(rhs);
  }

  return *this;
}

//_____________________________________________________________________
HelicityVSpinor* HelicityVSpinor::Clone() const
{
  // Virtual copy constructor
  return new HelicityVSpinor(*this);
}

//_____________________________________________________________________
void HelicityVSpinor::ToHelicityVSpinor(const Polarization::State& polState,
					 const double phi)
{
  // In HelicityVSpinor's constructor we obviously make a call
  // to Spinor's constructor. This means some components of the
  // spinor are incorrect. This function takes care of this.
  
  // We have called Spinor's constructor. This means the Pauli spinors
  // have not been rotated in the correct way. We need to correct for this
  complex<double> factor;
  if( polState==Spinor::Polarization::kUp )
    factor = exp(complex<double>(0.,phi/2.));
  else
    factor = exp(complex<double>(0.,-phi/2.));
  
  for(int i=0; i<4; ++i)
    (*fComponent)(i,0) *= factor;

  // In addition some components have the wrong sign.  
  if( polState==Spinor::Polarization::kUp ) {
    (*fComponent)(0,0) *= -1.;
  } else {
    (*fComponent)(1,0) *= -1.;
  }
}

///////////////////////////////////////////////////////////////////////////
//                                                                       //
// Spinor::LorentzRotation                                              //
//                                                                       //
// A representation of the Lorentz group on the four-dimensional Dirac space.
// Takes care of pure boosts and rotation or any combination. This class is
// closely linked to nucqcd::LorentzRotation which acts on Lorentz indices.
// 
// A concise treatment of the transformation rules for spinors can be found
// in section 5.9 (p.146-152) in
// "Relativistic Quantum Field Mechanics and Field Theory" by Franz Gross.
//                                                                       //
///////////////////////////////////////////////////////////////////////////



//______________________________________________________________________________
nucqcd::LorentzRotation HelicitySpinor::HelicityTransformation(const nucqcd::LorentzVector& p)
{
  // Compute the helicity transformation h(p) as defined in section 1.2.2 of
  // 'Spin in particle physics' by E.Leader.
  //
  //BEGIN_LATEX h(p) = r_{z}(#phi) #times r_{y}(#theta) #times l_{z}(#frac{|#vec{p}|}{p^{0}})END_LATEX
  return 
    nucqcd::LorentzRotation(0.,0.,p.P()/p.E())
    .RotateY(p.Theta())
    .RotateZ(p.Phi());
}

//______________________________________________________________________________
Spinor::LorentzRotation HelicitySpinor::HelicitySpinorTransformation(const nucqcd::LorentzVector& p)
{
  // Compute the helicity transformation h(p) as defined in section 1.2.2 of
  // 'Spin in particle physics' by E.Leader.
  //
  //BEGIN_LATEX h(p) = r_{z}(#phi) #times r_{y}(#theta) #times l_{z}(#frac{|#vec{p}|}{p^{0}})END_LATEX
  return 
    Spinor::LorentzRotation(0.,0.,p.P()/p.E())
    .RotateY(p.Theta()) 
    .RotateZ(p.Phi());
}

//______________________________________________________________________________
LorentzQuaternion HelicitySpinor::HelicityQuaternionTransformation(const nucqcd::LorentzVector& p)
{
  // Compute the helicity transformation h(p) as defined in section 1.2.2 of
  // 'Spin in particle physics' by E.Leader.
  //
  //BEGIN_LATEX h(p) = r_{z}(#phi) #times r_{y}(#theta) #times l_{z}(#frac{|#vec{p}|}{p^{0}})END_LATEX
  return 
    LorentzQuaternion(0.,0.,p.P()/p.E())
    .RotateY(p.Theta())
    .RotateZ(p.Phi());
}

//______________________________________________________________________________
nucqcd::LorentzRotation HelicitySpinor::WickRotation(const nucqcd::LorentzRotation& l,
						 const nucqcd::LorentzVector& p)
{
  // Compute the Wick helicity rotation as defined in (2.1.7) in section 2.1
  // of 'Spin in particle physics' by E.Leader.
  // The Lorentz transformation 'l', given as argument, acts on 4-vectors,...
  // however not on the reference frame.
  //
  //BEGIN_LATEX r(l,p) = h(l*p)^{-1} #times l #times h(l*p)END_LATEX
  return 
    HelicityTransformation(l*p).Inverse() 
    * l
    * HelicityTransformation(p);
}

//______________________________________________________________________________
LorentzQuaternion HelicitySpinor::WickRotation(const LorentzQuaternion& l,
						 const nucqcd::LorentzVector& p)
{
  // Compute the Wick helicity rotation as defined in (2.1.7) in section 2.1
  // of 'Spin in particle physics' by E.Leader.
  // The Lorentz transformation 'l', given as argument, acts on 4-vectors,...
  // however not on the reference frame.
  //
  //BEGIN_LATEX r(l,p) = h(l*p)^{-1} #times l #times h(l*p)END_LATEX
  return 
    HelicityQuaternionTransformation(l*p).Inverse() 
    * l
    * HelicityQuaternionTransformation(p);
}

//______________________________________________________________________________
void HelicitySpinor::WickRotationEulerAngles(const nucqcd::LorentzRotation& l,
					      const nucqcd::LorentzVector& p,
					      double& alpha, double& beta, 
					      double& gamma)
{
  // Compute the Wick helicity rotation as defined in (2.1.7) in section 2.1
  // of 'Spin in particle physics' by E.Leader.
  // The Lorentz transformation 'l', given as argument, acts on 4-vectors,...
  // however not on the reference frame.
  //
  //BEGIN_LATEX r(l,p) = h(l*p)^{-1} #times l #times h(l*p) = r(#alpha,#beta,#gamma)END_LATEX
  // We use the Y-convention Euler angles as explained in the documentation 
  // of nucqcd::Rotation.

  nucqcd::LorentzRotation wickRotation = WickRotation(l,p);

  // We know the wickRotation is a pure rotation, but ROOT doesn't give
  // us the possibility to turn a nucqcd::LorentzRotation in a nucqcd::Rotation. We will
  // copy nucqcd::Rotation::GetYTheta(), nucqcd::Rotation::GetYPhi() and nucqcd::Rotation::GetYPsi()
  // verbatim here, but calling wickRotation's members instead.

  // We define an underflow parameter to deal with sines and cosines near
  // the edges.
  const double underflow = 1.e-7;

  double s2 =  1.0 - wickRotation.ZZ()*wickRotation.ZZ();
  if (s2 < 0) {
    if( (fabs(wickRotation.ZZ())-1.) < underflow ) {
      s2 = 0;
    } 
    else {
      cerr << "WARNING in  HelicitySpinor::WickRotationEulerAngles("
	   << "const nucqcd::LorentzRotation&,const nucqcd::LorentzVector&,"
	   << "double&,double&,double&): "
	   << "|fzz| > 1" << endl;
      assert(1==0);
    }
  }
  const double sinTheta = std::sqrt(s2);

  if ( fabs(sinTheta) > underflow  ) {
    double cscTheta = 1/sinTheta;
    double cosAbsPhi =  wickRotation.ZY() * cscTheta;
    if( std::abs(cosAbsPhi-1.) < underflow ) {
      cosAbsPhi = 1.;
    } else if( std::abs(cosAbsPhi+1.) < underflow ) {
      cosAbsPhi = -1.;
    } else if ( std::abs(cosAbsPhi) > 1 ) {        // NaN-proofing
      cerr << "Error in  HelicitySpinor::WickRotationEulerAngles("
	   << "const nucqcd::LorentzRotation&,const nucqcd::LorentzVector&,"
	   << "double&,double&,double&): "
	   << "finds |cos(phi)| > 1" << endl;
      assert(1==0);
    }
    double absPhi;
    if( fabs(cosAbsPhi-1.) < underflow ) absPhi = 0.;
    else if( fabs(cosAbsPhi+1.) < underflow ) absPhi = nucqcd::pi;
    else absPhi= std::acos(cosAbsPhi);
    if (wickRotation.ZX() > 0) {
      alpha = absPhi;
    } else if (wickRotation.ZX() < 0) {
      alpha = -absPhi;
    } else if (wickRotation.ZY() > 0) {
      alpha = 0.0;
    } else {
      alpha = nucqcd::pi;
    }
  } else {              // sinTheta == 0 so |Fzz| = 1
    double cosAbsPhi = wickRotation.XX();
    double absPhi;
    if( fabs(cosAbsPhi-1.) < underflow ) absPhi = 0.;
    else if( fabs(cosAbsPhi+1.) < underflow ) absPhi = (nucqcd::pi/2.);
    else absPhi= .5 * std::acos(cosAbsPhi);
    if (wickRotation.XY() > 0) {
      alpha =  -absPhi;
    } else if (wickRotation.XY() < 0) {
      alpha =   absPhi;
    } else if (wickRotation.XX()>0) {
      alpha = 0.0;
    } else {
      alpha = wickRotation.ZZ() * (nucqcd::pi/2.);
    }
  }

  // GetYPhi()
  alpha += nucqcd::pi/2.0;

  // GetYTheta()
  double cosBeta = wickRotation.ZZ();
  if( fabs(cosBeta-1.) < underflow ) beta = 0.;
  else if( fabs(cosBeta+1.) < underflow ) beta = nucqcd::pi;
  else beta = std::acos(cosBeta);

  // GetXPsi(): store the finalPsi in gamma
  if ( fabs(sinTheta) > underflow ) {
    double cscTheta = 1/sinTheta;
    double cosAbsPsi =  - wickRotation.YZ() * cscTheta;
    if ( std::abs(cosAbsPsi) > 1 ) {        // NaN-proofing
      cerr << "WARNING in  HelicitySpinor::WickRotationEulerAngles("
	   << "const nucqcd::LorentzRotation&,const nucqcd::LorentzVector&,"
	   << "double&,double&,double&): "
	   << "GetPsi(): | cos psi | > 1" << endl;
      cosAbsPsi = 1;
    }
    double absPsi;
    if( fabs(cosAbsPsi-1.) < underflow ) absPsi = 0.;
    else if( fabs(cosAbsPsi+1.) < underflow ) absPsi = nucqcd::pi;
    else absPsi= std::acos(cosAbsPsi);
    if (wickRotation.XZ() > 0) {
      gamma = absPsi;
    } else if (wickRotation.XZ() < 0) {
      gamma = -absPsi;
    } else {
      gamma = (wickRotation.YZ() < 0) ? 0 : nucqcd::pi;
    }
  } else {              // sinTheta == 0 so |Fzz| = 1
    double cosAbsPsi = wickRotation.XX();
    if ( std::abs(cosAbsPsi) > 1 ) {        // NaN-proofing
      cerr << "WARNING in  HelicitySpinor::WickRotationEulerAngles("
	   << "const nucqcd::LorentzRotation&,const nucqcd::LorentzVector&,"
	   << "double&,double&,double&): "
	   << "GetPsi(): | fxx | > 1" << endl;
      cosAbsPsi = 1;
    }
    double absPsi;
    if( fabs(cosAbsPsi-1.) < underflow ) absPsi = 0.;
    else if( fabs(cosAbsPsi+1.) < underflow ) absPsi = (nucqcd::pi/2.);
    else absPsi= .5 * std::acos(cosAbsPsi);
    if (wickRotation.YX() > 0) {
      gamma = absPsi;
    } else if (wickRotation.YX() < 0) {
      gamma = -absPsi;
    } else {
      gamma = (wickRotation.XX() > 0) ? 0 : (nucqcd::pi/2.);
    }
  }

  // GetYPsi()
  gamma -= nucqcd::pi/2.0;
}

//______________________________________________________________________________
Matrix<2,2> HelicitySpinor::RotationMatrix(const LorentzQuaternion& l,
					    const nucqcd::LorentzVector& p)
{
  // Compute the Wick helicity rotation as defined in (2.1.7) in section 2.1
  // of 'Spin in particle physics' by E.Leader and determine the corresponding
  // Wigner rotation matrix for spin-1/2 particles.
  //BEGIN_LATEX
  //U(l)|p,#lambda> = #sum_{#lambda'} M_{#lambda,#lambda'} |l*p,#lambda'>
  //END_LATEX
  // with
  //BEGIN_LATEX M_{#lambda,#lambda'} = D_{#lambda,#lambda'}#left(r(l,p)#right)END_LATEX
  //
  // The Lorentz transformation 'l', given as argument, acts on 4-vectors,...
  // however not on the reference frame.
  double omega;				    
  nucqcd::Vector3 axis,boost;
  WickRotation(l,p).Decompose(omega,axis,boost);
  const double theta = axis.Theta();
  const double phi = axis.Phi();
  const complex<double> expIphi = exp(complex<double>(0.,phi+(nucqcd::pi/2.)));
  const complex<double> expMIphi = exp(complex<double>(0.,-phi+(nucqcd::pi/2.)));

  // This formula is taken from Eq.(18) in section (6.2.4) of "Quantum Theory
  // of Angular Momentum" by D.Varshalovich, A.Moskalev, V.Khersonskii.
  return Matrix<2,2>(complex<double>(cos(omega/2.),-sin(omega/2.)*cos(theta)),
		     (-sin(omega/2.)*sin(theta))*expIphi,
		     (-sin(omega/2.)*sin(theta))*expMIphi,
		     complex<double>(cos(omega/2.),sin(omega/2.)*cos(theta)));
}

//______________________________________________________________________________
Matrix<2,2> HelicitySpinor::RotationMatrix(const nucqcd::LorentzRotation& l,
					    const nucqcd::LorentzVector& p)
{
  // Compute the Wick helicity rotation as defined in (2.1.7) in section 2.1
  // of 'Spin in particle physics' by E.Leader and determine the corresponding
  // Wigner rotation matrix for spin-1/2 particles.
  //BEGIN_LATEX
  //U(#Lambda)|p,#lambda> = #sum_{#lambda'} M_{#lambda,#lambda'} |#Lambda p,#lambda'>
  //END_LATEX
  // with
  //BEGIN_LATEX M_{#lambda,#lambda'} = D_{#lambda,#lambda'}#left(r(l,p)#right)END_LATEX
  //
  // The Lorentz transformation 'l', given as argument, acts on 4-vectors,...
  // however not on the reference frame.
  //
  // Due to the 2-to-1 homomorphism between SU(2) and O(3) this method is not
  // fail-safe. It is recommended to use the
  // RotationMatrix(const LorentzQuaternion&,const nucqcd::LorentzVector&) method.
  double alpha,beta,gamma;
  WickRotationEulerAngles(l,p,alpha,beta,gamma);

  // This formula is taken from Appendix A of 'Spin in particle physics' by E.Leader
  return Matrix<2,2>(exp(complex<double>(0.,-.5*(alpha+gamma)))*cos(beta/2.),
		     exp(complex<double>(0.,.5*(alpha-gamma)))*sin(beta/2.),
		     -exp(complex<double>(0.,-.5*(alpha-gamma)))*sin(beta/2.),
		     exp(complex<double>(0.,.5*(alpha+gamma)))*cos(beta/2.));
}


}  // namespace nucqcd
