/*
 * Spinor_LorentzRotation.cpp
 * Spinor::LorentzRotation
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

//______________________________________________________________________________
Spinor::LorentzRotation::LorentzRotation()
: fTransformation(1.)
{
  // Default constructor (unity)
}

//______________________________________________________________________________
Spinor::LorentzRotation::LorentzRotation(const nucqcd::Rotation& rot)
: fTransformation(1.)
{
  // Constructor
  // Initialize transformation in spinor space corresponding to the given rotation
  double theta;
  nucqcd::Vector3 axis;
  rot.AngleAxis(theta,axis);
  SetRotation( theta*axis.X(), theta*axis.Y(), theta*axis.Z() );
}

//______________________________________________________________________________
Spinor::LorentzRotation::LorentzRotation(const nucqcd::Vector3& boostVector)
: fTransformation(1.)
{
  // Constructor
  // Initialize transformation in spinor space corresponding to the given boost
  SetBoost(boostVector.X(),boostVector.Y(),boostVector.Z());
}

//______________________________________________________________________________
Spinor::LorentzRotation::LorentzRotation(double betaX, double betaY, double betaZ)
: fTransformation(1.)
{
  // Constructor
  // Initialize transformation in spinor space corresponding to the given boost
  SetBoost(betaX,betaY,betaZ);
}

//______________________________________________________________________________
Spinor::LorentzRotation& Spinor::LorentzRotation::Invert()
{
  // Invert the transformation
  fTransformation = fTransformation.Conjugate();
  return *this;
}

//______________________________________________________________________________
Spinor::LorentzRotation Spinor::LorentzRotation::Inverse() const
{
  // Calculate the inverse transformation
  LorentzRotation inverse = *this;
  return inverse.Invert();
}

//______________________________________________________________________________
Spinor Spinor::LorentzRotation::operator*(const Spinor& rhs) const
{
  // Apply the current transformation to the spinor indices
  Spinor rotated = rhs;
  (*rotated.fComponent) = fTransformation * (*rotated.fComponent);
  return rotated;
}

//______________________________________________________________________________
Spinor::LorentzRotation Spinor::LorentzRotation::operator*(const LorentzRotation& m) const
{
  // Compound two transformations
  LorentzRotation product = m;
  product.Transform(*this);
  return product;
}

//______________________________________________________________________________
Spinor::LorentzRotation& Spinor::LorentzRotation::operator*=(const LorentzRotation& m)
{
  // Compound two transformations
  LorentzRotation product = m;
  product.Transform(*this);
  return *this = product;
}

//______________________________________________________________________________
GammaStructure Spinor::LorentzRotation::operator*(const GammaStructure& rhs) const
{
  return static_cast<const GammaStructure&>(*this) * rhs;
}

//______________________________________________________________________________
Spinor::LorentzRotation& Spinor::LorentzRotation::Rotate(double angle, const nucqcd::Vector3& axis)
{
  // Rotate over a certain angle around an axis
  SetRotation(angle*axis.X(),angle*axis.Y(),angle*axis.Z());
  return *this;
}

//______________________________________________________________________________
Spinor::LorentzRotation& Spinor::LorentzRotation::Transform(const LorentzRotation& m)
{
  // Compound two transformations, e.g. a.Transform(b) --> a=b*a
  fTransformation = m.fTransformation * fTransformation;
  return *this;
}

//______________________________________________________________________________
void Spinor::LorentzRotation::SetBoost(double betaX, double betaY, double betaZ)
{
  // Construct the transformation matrix for a pure boost defined by BEGIN_LATEX #vec{#beta}=(#beta_{x},#beta_{y},#beta_{z})END_LATEX:
  //BEGIN_LATEX S(L_{#vec{#beta}}) = cosh#frac{#xi}{2} + #sum_{i} sinh#frac{#xi}{2} #beta_{i} #gamma_{0} #gamma_{i} END_LATEX
  // with BEGIN_LATEX #xi END_LATEX the rapidity.

  // Parameters of Pure Lorentz boost
  double beta = sqrt( betaX*betaX + betaY*betaY + betaZ*betaZ );
  double coshksi = sqrt( (1./sqrt(1.-beta*beta) + 1.)/2. );
  double sinhksi = sqrt( (1./sqrt(1.-beta*beta) - 1.)/2. );
  
  // Do nothing in case of no boost
  if( beta<nucqcd::strange_underflow ) return;

  // Define the transformation matrix
  fTransformation = 
    GammaStructure(coshksi, // 1
  		   0., // G5
  		   0., // G0
  		   0., // G1
  		   0., // G2
  		   0., // G3
  		   0., // G5 G0
  		   0., // G5 G1
  		   0., // G5 G2
  		   0., // G5 G3
  		   sinhksi*betaX/beta, // G0 G1
  		   sinhksi*betaY/beta, // G0 G2
  		   sinhksi*betaZ/beta, // G0 G3
  		   0.,  // G5 G0 G1
  		   0.,  // G5 G0 G2 
  		   0.)  // G5 G0 G3
    * fTransformation;
}

//______________________________________________________________________________
void Spinor::LorentzRotation::SetRotation(double thetaX, double thetaY, double thetaZ)
{
  // Construct the transformation matrix for a pure rotation defined by BEGIN_LATEX #vec{#theta}=(#theta_{x},#theta_{y},#theta_{z})END_LATEX:
  //BEGIN_LATEX S(L_{#vec{#theta}}) = cosh#frac{#theta}{2} -i #sum_{i} sinh#frac{#theta}{2} #theta_{i} #gamma_{5} #gamma_{0} #gamma_{i} END_LATEX

  // Parameters of Pure rotation
  double theta = sqrt( thetaX*thetaX + thetaY*thetaY + thetaZ*thetaZ );
  double costheta = cos(theta/2.);
  complex<double> sintheta = complex<double>(0., -sin(theta/2.) );
 
  // Do nothing in case of no rotation
  if( theta<nucqcd::strange_underflow ) return;

  // Define the transformation matrix
  fTransformation = 
    GammaStructure(costheta, // 1
		   0., // G5
		   0., // G0
		   0., // G1
		   0., // G2
		   0., // G3
		   0., // G5 G0
		   0., // G5 G1
		   0., // G5 G2
		   0., // G5 G3
		   0., // G0 G1
		   0., // G0 G2
		   0., // G0 G3
		   sintheta*thetaX/theta,  // G5 G0 G1
		   sintheta*thetaY/theta,  // G5 G0 G2 
		   sintheta*thetaZ/theta)  // G5 G0 G3
    * fTransformation;
}

//______________________________________________________________________________


//______________________________________________________________________________
ostream& operator<<(ostream& output, const Spinor::LorentzRotation& rhs) 
{
  return output << static_cast<const GammaStructure&>(rhs);
}

//______________________________________________________________________________
Matrix<4,1> operator*(const Matrix<4,4>& lhs, const Spinor& rhs)
{ 
  return lhs * (Matrix<4,1>)rhs; 
}

//______________________________________________________________________________
complex<double> operator*(const Matrix<1,4>& lhs, const Spinor& rhs)
{ 
  return lhs * (Matrix<4,1>)rhs; 
}

//______________________________________________________________________________
Matrix<4,1> operator*(const GammaStructure& lhs, const Spinor& rhs)
{
  return (Matrix<4,4>)lhs * (Matrix<4,1>)rhs;
}


}  // namespace nucqcd
