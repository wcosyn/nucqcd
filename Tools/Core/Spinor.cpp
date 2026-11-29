/*
 * Spinor.cpp
 *
 * Author: Pieter Vancraeyveld (pieter.vancraeyveld@ugent.be)
 *
 * Work started on: August,10 2009
 *
 */

#include <Tools/Core/Spinor.hpp>
#include <Tools/Core/ErrorMessage.hpp>
#include <Tools/Core/LorentzQuaternion.hpp>
#include <Tools/Core/constants.hpp>
//#include <numtoa.h>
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

///////////////////////////////////////////////////////////////////////////
//                                                                       //
// Spinor                                                               //
//                                                                       //
// Dirac spinor for on-mass shell spin-1/2 particles                     //
//
//BEGIN_LATEX
//u(#vec{p},s) = #sqrt{E_{p}+m}#left( #splitline{1}{#frac{#vec{#sigma}#upoint#vec{p}}{E_{p}+m}} #right) #chi^{s},
//END_LATEX
// with BEGIN_LATEX E_{p} = #sqrt{#vec{p}^{2}+m^{2}} END_LATEX.
// See documentation of Spinor::Polarization::GetPauliSpinor for the 
// definition of the two-component spinors BEGIN_LATEX #chi^{s} END_LATEX.
//                                                                       //
///////////////////////////////////////////////////////////////////////////


//_____________________________________________________________________
const FourVector< Matrix<2,2> > Spinor::kSigmaPauli
(Matrix<2,2>(1.0,0.0,0.0,1.0),        // t-component
 Matrix<2,2>(0.0,1.0,1.0,0.0),        // x-component
 Matrix<2,2>(0.0,
	     complex<double>(0,-1.0),
	     complex<double>(0,1.0),
	     0.0),                    // y-component
 Matrix<2,2>(1.0,0.0,0.0,-1.0));      // z-component

//_____________________________________________________________________
Spinor::Spinor(double px,double py,double pz,double mass, const Polarization& pol,
		 Normalization norm, int energyState)
  : fComponent(new Matrix<4,1>)
{
  // Protected Constructor
  // Allows to initialize the spinor for negative energy states. Needed by 
  // VSpinor.
  //
  // (px,py,pz) is the momentum of the particle with mass 'mass'
  // It's polarization state is given by 'pol'
  // 'norm' defines the normalization convention of the spinors
  // 'energyState' specifies whether you want positive or negative energy solutions.
  assert(fComponent); // check allocation
  InitializeSpinor(px,py,pz,mass,pol,norm,energyState);
}

//_____________________________________________________________________
Spinor::Spinor(const nucqcd::LorentzVector& v, double mass, const Polarization& pol, 
		 Normalization norm)
  : fComponent(new Matrix<4,1>)
{
  // Constructor
  //
  // 'v' is the 4momentum of the particle with mass 'mass'. The particle
  // needn't be on-mass shell.
  // It's polarization state is given by 'pol'
  // 'norm' defines the normalization convention of the spinors
  assert(fComponent); // check allocation
  InitializeSpinor(v.X(),v.Y(),v.Z(),mass,pol,norm,+1);
}

//_____________________________________________________________________
Spinor::Spinor(const FourVector<double>& v, double mass, const Polarization& pol,
		 Normalization norm)
  : fComponent(new Matrix<4,1>)
{
  // Constructor
  //
  // 'v' is the 4momentum of the particle with mass 'mass'. The particle
  // needn't be on-mass shell.
  // It's polarization state is given by 'pol'
  // 'norm' defines the normalization convention of the spinors
  assert(fComponent); // check allocation
  InitializeSpinor(v[1],v[2],v[3],mass,pol,norm,+1);
}

//_____________________________________________________________________

//_____________________________________________________________________
Spinor::Spinor(const Spinor& rhs)
  : fComponent(new Matrix<4,1>(*rhs.fComponent))
{
  // Copy constructor

  assert(fComponent); // check allocation
}

//_____________________________________________________________________
Spinor::~Spinor()
{
  // Destructor
  delete fComponent;
}

//_____________________________________________________________________
Spinor& Spinor::operator=(const Spinor& rhs)
{
  // Assignment
  if( this!=&rhs) { // avoid self-assignment
    *fComponent=*rhs.fComponent;
  }

  return *this;
}

//_____________________________________________________________________
Spinor* Spinor::Clone() const
{
  // Virtual copy constructor
  return new Spinor(*this);
}

//______________________________________________________________________________


//______________________________________________________________________________
void Spinor::InitializeSpinor(double px, double py, double pz, double mass,
			       const Polarization& pol, Normalization norm,
			       int energyState)
{
  // Initialize the spinor following the conventions of Bjorken&Drell and Gross.
  // See eq.(A.15) on p.596 of 
  // Gross,'Relativistic Quantum Mechanics and Field Theory'
  //
  // The sign of energyState determines whether we calculate the positive
  // or negative energy solution.

  Matrix<2,2> pSigma //  = vect(p) * vect(sigma)
    = px * kSigmaPauli[1]
    + py * kSigmaPauli[2] 
    + pz * kSigmaPauli[3];
  double frontFactor // = sqrt(Ep+m)
    = sqrt(sqrt(px*px+py*py+pz*pz+mass*mass)+mass); 
  Matrix<2,1> temp; // an intermediate 2x1 matrix
  
  // the first two components of the spinor (large component)
  temp = frontFactor * pol.GetPauliSpinor(energyState);
  if(energyState>0) {
    (*fComponent)(0,0) = temp(0,0);
    (*fComponent)(1,0) = temp(1,0);
  } else {
    (*fComponent)(2,0) = temp(0,0);
    (*fComponent)(3,0) = temp(1,0);
  }
  
  // the two last components of the spinor (small component)
  temp = (pSigma * pol.GetPauliSpinor(energyState)) *(1./frontFactor);
  if(energyState>0) {
    (*fComponent)(2,0) = temp(0,0);
    (*fComponent)(3,0) = temp(1,0);
  } else {
    (*fComponent)(0,0) = temp(0,0);
    (*fComponent)(1,0) = temp(1,0);
  }

  // Finally make sure the spinor is normalized correctly
  if( norm==kUnity) fComponent->operator*=( 1./sqrt(2.*mass) );
}

//______________________________________________________________________________
Matrix<1,4> Spinor::Bar(const Spinor& spinor)
{
  // BEGIN_LATEX
  // Bar(u) = #bar{u} = u^{T}#gamma_{0}
  // END_LATEX
  return (((Matrix<4,1>)spinor).H())*G0;
}

//______________________________________________________________________________
ostream& operator<<(ostream& output, const Spinor& rhs) 
{
  return output << static_cast<const Matrix<4,1>&>(rhs);
}

///////////////////////////////////////////////////////////////////////////
//                                                                       //
// Spinor::Polarization                                                 //
//                                                                       //
// Polarization state of a spin-1/2 Dirac particle                       //
//                                                                       //
///////////////////////////////////////////////////////////////////////////


//______________________________________________________________________________
Spinor::Polarization::Polarization(double theta, double phi,
				    State polState)
  : fTheta(theta), fPhi(phi), fPolarizationState(polState)
{
  // Constructor

  SetTheta(theta);
  SetPhi(phi);
}

//______________________________________________________________________________

//______________________________________________________________________________
Spinor::Polarization::Polarization(const Polarization& rhs)
  : fTheta(rhs.fTheta), fPhi(rhs.fPhi), fPolarizationState(rhs.fPolarizationState)
{
  // Copy constructor
}

//______________________________________________________________________________
Spinor::Polarization::~Polarization()
{
  // Destructor
}

//______________________________________________________________________________
Spinor::Polarization& Spinor::Polarization::operator=(const Polarization& rhs)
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
bool Spinor::Polarization::operator==(const Polarization& rhs)
{
  // Comparison

  return 
    fabs(fTheta-rhs.fTheta)<nucqcd::strange_underflow &&
    fabs(fPhi-rhs.fPhi)<nucqcd::strange_underflow &&
    fPolarizationState==rhs.fPolarizationState;
}

//______________________________________________________________________________
bool Spinor::Polarization::operator==(State polarizationState)
{
  // Compare states
  return fPolarizationState==polarizationState;
}

//______________________________________________________________________________
void Spinor::Polarization::SetTheta(double theta)
{
  // Set the polar angle of the spin quantization axis (in rad)

  if( theta<0. || theta>nucqcd::pi ) {
    throw std::out_of_range(nucqcd::ErrorMessage() << "ERROR in Spinor::Polarization::SetTheta(double): "
	 << "polar angle not in range [0,pi].");
  }

  fTheta = theta;
}

//______________________________________________________________________________
void Spinor::Polarization::SetPhi(double phi)
{
  // Set the azimuthal angle of the spin quantization axis (in rad)
  fPhi = phi;
}

//______________________________________________________________________________
Spinor::Polarization& Spinor::Polarization::operator++()
{
  // Move the polarization state one-up like this ++spinorPolarization

  if(fPolarizationState==kDown) fPolarizationState=kUp;

  return *this;
}

//______________________________________________________________________________
Spinor::Polarization& Spinor::Polarization::operator--()
{
  // Move the polarization state one-down like this --spinorPolarization

  if(fPolarizationState==kUp) fPolarizationState=kDown;

  return *this;
}

//______________________________________________________________________________
Spinor::Polarization& Spinor::Polarization::Invert()
{
  // Inverts the polarization state
  if(fPolarizationState==kUp) fPolarizationState=kDown;
  else fPolarizationState=kUp;

  return *this;
}

//______________________________________________________________________________
Spinor::Polarization Spinor::Polarization::Inverse() const
{
  // Returns an object with the inverse polarization state
  Polarization inverse = *this;

  return inverse.Invert();
}

//______________________________________________________________________________
Matrix<2,1> Spinor::Polarization::GetPauliSpinor(int eSolution) const
{
  // Determine the 2-component spinor which depends upon the 
  // polarization state and the orientation of the quantization 
  // axis defined by theta and phi.
  // if oriented along z-axis this spinor is either (1,0) or (0,1) 
  // depending on the polarization state.
  // For other polarization axes, the spinor is obtained through combinations
  // with Wigner D-matrices. We find
  //BEGIN_LATEX #chi^{1/2} = #left(#splitline{cos#frac{#theta}{2}}{e^{i#phi}sin#frac{#theta}{2}}#right) END_LATEX ,  BEGIN_LATEX #chi^{-1/2} = #left(#splitline{-e^{-i#phi}sin#frac{#theta}{2}}{cos#frac{#theta}{2}}#right) END_LATEX
  //
  // The pauli spinor for particles and anti-particles is different. This is
  // indicated by the sign of the argument. We define
  // BEGIN_LATEX #eta^{s} = #chi^{-s} END_LATEX
 
  Matrix<2,1> pauliSpinor;

  // Positive energy solutions (particles)
  if(eSolution>0) {
    // polarization = -1/2
    if( fPolarizationState==kDown )
      {
	pauliSpinor(0,0) = -sin(fTheta/2.0)
	  *exp(complex<double>(0,-fPhi));
	pauliSpinor(1,0) = cos(fTheta/2.0);
      }
    // polarization = +1/2
    else if( fPolarizationState==kUp )
      {
	pauliSpinor(0,0) = cos(fTheta/2.0);
	pauliSpinor(1,0) = sin(fTheta/2.0)
	  *exp(complex<double>(0,fPhi));
      }
  } // positive energy solutions

  // Negative energy solutions (anti-particles)
  else if( eSolution<0 ) {
    // polarization = 1/2
    if( fPolarizationState==kUp )
      {
	pauliSpinor(0,0) = -sin(fTheta/2.0)
	  *exp(complex<double>(0,-fPhi));
	pauliSpinor(1,0) = cos(fTheta/2.0);
      }
    // polarization = -1/2
    else if( fPolarizationState==kDown )
      {
	pauliSpinor(0,0) = cos(fTheta/2.0);
	pauliSpinor(1,0) = sin(fTheta/2.0)
	  *exp(complex<double>(0,fPhi));
      }
  } // negative energy solutions

  return pauliSpinor;
}

//______________________________________________________________________________
Spinor::Polarization::operator int() const
{
  // Cast polarization state to int: 
  // returns magnetic quantum number multiplied by two

  if( fPolarizationState==kUp ) return 1;
  else if( fPolarizationState==kDown ) return -1;

  return INT_MAX;
}

//______________________________________________________________________________
Spinor::Polarization::operator State() const
{
  // Cast to polarization state
  return fPolarizationState;
}


///////////////////////////////////////////////////////////////////////////
//                                                                       //
// VSpinor                                                              //
//                                                                       //
// Dirac spinor for negative energy on-mass shell spin-1/2 particles     //
//
//BEGIN_LATEX
//v(#vec{p},s) = C u^{T}(#vec{p},s) = #sqrt{E_{p}+m}#left( #splitline{#frac{#vec{#sigma}#upoint#vec{p}}{E_{p}+m}}{1} #right) #eta^{s},
//END_LATEX
// with BEGIN_LATEX E_{p} = #sqrt{#vec{p}^{2}+m^{2}} END_LATEX and BEGIN_LATEX C=-i#gamma^{0}#gamma^{2} END_LATEX.
// See documentation of Spinor::Polarization::GetPauliSpinor for the 
// definition of the two-component spinors BEGIN_LATEX #eta^{s} END_LATEX.
//                                                                       //
///////////////////////////////////////////////////////////////////////////


}  // namespace nucqcd

