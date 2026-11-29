/*
 * Kinematics.cpp
 *
 * \author Pieter Vancraeyveld <pieter.vancraeyveld@ugent.be>
 * \author Tom Vrancx <tom.vrancx@ugent.be>
 
 * \copyright
 * This program is free software; you can redistribute it and/or
 * modify it under the terms of the GNU General Public License as
 * published by the Free Software Foundation; either version 2 of
 * the License, or (at your option) any later version.
 * This program is distributed in the hope that it will be useful, but
 * WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU
 * General Public License for more details at
 * http://www.gnu.org/copyleft/gpl.html
 *
 */

//////////////////////////////////////////////////////////////////////////////////////
//                                                                                  //
// Kinematics                                                                      //
//                                                                                  //
// Kinematics allows to calculate kinematics for g N -> K Y.                       //
// All quantities are in MeV or rad.   
//
// The kinematics are solved in the reference frame where
// * the z-axis lies along the photon's momentum
// * the x-axis defined by the component of the kaon momentum perpendicular to the
//   z-axis
// * y ~ z times x
//                                                                                  //
// Kinematics is designed to work with a fixed number of final states, confusingly //
// labeled isospin channels:                                                        //
//   (1)   ===>   g + p   ->  K+ + L0                                               //
//   (2)   ===>   g + p   ->  K+ + S0                                               //
//   (3)   ===>   g + p   ->  K0 + S+                                               //
//   (4)   ===>   g + n   ->  K0 + L0                                               //
//   (5)   ===>   g + n   ->  K0 + S0                                               //
//   (6)   ===>   g + n   ->  K+ + S-                                               //
//   (7)   ===>   g + p   ->  P0 + p                                                //
//   (8)   ===>   g + p   ->  P+ + n                                                //
//   (9)   ===>   g + n   ->  P0 + n                                                //
//   (10)  ===>   g + n   ->  P- + p                                                //
//   (11)  ===>   K- + p  ->  g  + L0                                               //
//   (12)  ===>   K- + p  ->  g  + S0                                               //
//
// The user needs to specify 2, 3 or 4 variables to unambiguously fix the kinematics.
// Obviously, he/she needs to make sure the variabels of choice are independent.
// More info can be found in SetFormat(const char*).
//                                                                                  //
//////////////////////////////////////////////////////////////////////////////////////

#include <iostream>
#include <Tools/Core/ErrorMessage.hpp>
#include <iomanip>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <Tools/Core/StringUtil.hpp>
#include <Tools/Kinematics/Kinematics.hpp>
// #include <numtoa.h>
#include <vector>
#include <cassert>
#include <stdexcept>
#include <string>

namespace nucqcd {


using std::sqrt;
using std::cout;
using std::cerr;
using std::endl;
using std::vector;

/*!
 * \class Kinematics
 *
 * A Kinematics object represents a series of kinematic points for
 * photon or electron induced production of 2 particles off a nucleon.
 *
 * See http://rprmodel.ugent.be/api/Kinematics.html.
 *
 * \author Pieter Vancraeyveld <pieter.vancraeyveld@ugent.be>
 * \author Tom Vrancx <tom.vrancx@ugent.be>
 * 
 */


//_____________________________________________________________________

//_____________________________________________________________________
Kinematics::Kinematics(int isospin, const char *format, 
			 double var1, double var2)
  : fFormat(0)
  ,fIsospin(isospin)
  ,fNVars(2)
  ,fMp(0.0)
  ,fMk(0.0)
  ,fMy(0.0)
  ,fWlab(0.0)
  ,fWcm(0.0)
  ,fKlab(0.0)
  ,fKcm(0.0)
  ,fPk(0.0)
  ,fPklab(0.0)
  ,fCosthkcm(0.0), fCosthklab(0.),fPYlab(0.),fCosthYlab(0.)
  ,fQsquared(0.0)
  ,fXb(0.0)
  ,fW(0.0)
  ,fS(0.0)
  ,fT(0.0)
  ,fU(0.0)
  ,fPhi(0)
  ,fPhiMin(0)
  ,fIsPhysical(false)
  ,fNrOfPhysicals(-1)
  ,fVar()
  ,fEVar(0)
  ,fAVar(0)
  ,fIsVar()
  ,fLowerLimit()
  ,fUpperLimit()
  ,fStepSize()
  ,fNumberOfSteps()
  ,fStepVar()
{
  // Constructor
  //
  // The user needs to specify 
  // * the isospin channel (see SetIsospin(int) for more info).
  // * 2 independent variables with the 'format' string. See SetFormat(const char*)
  //   for info about what constitutes a valid format string.
  // * the initial values (var1-2) of the independent variables in the same order as listed
  //  in the format string.
  //
  // The variables Q^2 and phi will be set to zero.

  ChangeIsospinChannel(isospin);

  ReadFormatString(format);
  if( fNVars != 2 ) {
    cerr << "ERROR in Kinematics::Kinematics(const char*,const char*,int,const char*,"
	 << "double,double): "
	 << "Constructor requires 2 independent variables in format string." << endl;
    assert( fNVars==2 );
  }

  *fVar[0] = var1;
  *fVar[1] = var2;
  UpdateKinematics();

  InitializeArrays();
}

//_____________________________________________________________________
Kinematics::Kinematics(int isospin, const char *format, 
			 double var1, double var2, double var3)
  : fFormat(0)
  ,fIsospin(isospin)
  ,fNVars(3)
  ,fMp(0.0)
  ,fMk(0.0)
  ,fMy(0.0)
  ,fWlab(0.0)
  ,fWcm(0.0)
  ,fKlab(0.0)
  ,fKcm(0.0)
  ,fPk(0.0)
  ,fPklab(0.0)
  ,fCosthkcm(0.0), fCosthklab(0.),fPYlab(0.),fCosthYlab(0.)
  ,fQsquared(0.0)
  ,fXb(0.0)
  ,fW(0.0)
  ,fS(0.0)
  ,fT(0.0)
  ,fU(0.0)
  ,fPhi(0)
  ,fPhiMin(0)
  ,fIsPhysical(false)
  ,fNrOfPhysicals(-1)
  ,fVar()
  ,fEVar(0)
  ,fAVar(0)
  ,fIsVar()
  ,fLowerLimit()
  ,fUpperLimit()
  ,fStepSize()
  ,fNumberOfSteps()
  ,fStepVar()
{
  // Constructor
  //
  // The user needs to specify 
  // * the isospin channel (see SetIsospin(int) for more info).
  // * the 3 independent variables with the 'format' string. See SetFormat(const char*)
  //   for info about what constitutes a valid format string.
  // * the initial values (var1-3) of the independent variables in the same order as listed
  //  in the format string.
  //
  // The unspecified variable Q^2 and/or phi will be set to zero.

  ChangeIsospinChannel(isospin);

  ReadFormatString(format);
  if( fNVars != 3 ) {
    cerr << "ERROR in Kinematics::Kinematics(const char*,const char*,int,const char*,"
	 << "double,double,double): "
	 << "Constructor requires 3 independent variables in format string." << endl;
    assert( fNVars==3 );
  }

  *fVar[0] = var1;
  *fVar[1] = var2;
  *fVar[2] = var3;
  UpdateKinematics();

  InitializeArrays();
}

//_____________________________________________________________________
Kinematics::Kinematics(int isospin, const char *format, 
			 double var1, double var2, double var3, double var4)
  : fFormat(0)
  ,fIsospin(isospin)
  ,fNVars(4)
  ,fMp(0.0)
  ,fMk(0.0)
  ,fMy(0.0)
  ,fWlab(0.0)
  ,fWcm(0.0)
  ,fKlab(0.0)
  ,fKcm(0.0)
  ,fPk(0.0)
  ,fPklab(0.0)
  ,fCosthkcm(0.0)
  ,fQsquared(0.0)
  ,fXb(0.0)
  ,fW(0.0)
  ,fS(0.0)
  ,fT(0.0)
  ,fU(0.0)
  ,fPhi(0)
  ,fPhiMin(0)
  ,fIsPhysical(false)
  ,fNrOfPhysicals(-1)
  ,fVar()
  ,fEVar(0)
  ,fAVar(0)
  ,fIsVar()
  ,fLowerLimit()
  ,fUpperLimit()
  ,fStepSize()
  ,fNumberOfSteps()
  ,fStepVar()
{
  // Constructor
  //
  // The user needs to specify 
  // * the isospin channel (see SetIsospin(int) for more info).
  // * the 4 independent variables with the 'format' string. See SetFormat(const char*)
  //   for info about what constitutes a valid format string.
  // * the initial values (var1-4) of the independent variables in the same order as listed
  //  in the format string.

  ChangeIsospinChannel(isospin);

  ReadFormatString(format);
  if( fNVars != 4 ) {
    cerr << "ERROR in Kinematics::Kinematics(const char*,const char*,int,const char*,"
	 << "double,double,double,double): "
	 << "Constructor requires 4 independent variables in format string." << endl;
    assert( fNVars==4 );
  }

  *fVar[0] = var1;
  *fVar[1] = var2;
  *fVar[2] = var3;
  *fVar[3] = var4;
  UpdateKinematics();

  InitializeArrays();
}

//_____________________________________________________________________
Kinematics::Kinematics(const Kinematics& toCopy)
  : fFormat(0)
  ,fIsospin(toCopy.fIsospin)
  ,fNVars(toCopy.fNVars)
  ,fMp(toCopy.fMp)
  ,fMk(toCopy.fMk)
  ,fMy(toCopy.fMy)
  ,fWlab(toCopy.fWlab)
  ,fWcm(toCopy.fWcm)
  ,fKlab(toCopy.fKlab)
  ,fKcm(toCopy.fKcm)
  ,fPk(toCopy.fPk)
  ,fPklab(toCopy.fPklab)
  ,fCosthkcm(toCopy.fCosthkcm),fCosthklab(toCopy.fCosthklab),fPYlab(toCopy.fPYlab),fCosthYlab(toCopy.fCosthYlab)
  ,fQsquared(toCopy.fQsquared)
  ,fXb(toCopy.fXb)
  ,fW(toCopy.fW)
  ,fS(toCopy.fS)
  ,fT(toCopy.fT)
  ,fU(toCopy.fU)
  ,fPhi(toCopy.fPhi)
  ,fPhiMin(toCopy.fPhiMin)
  ,fIsPhysical(toCopy.fIsPhysical)
  ,fNrOfPhysicals(toCopy.fNrOfPhysicals)
  ,fVar()
  ,fEVar(0)
  ,fAVar(0)
  ,fIsVar(toCopy.fIsVar)
  ,fLowerLimit(toCopy.fLowerLimit)
  ,fUpperLimit(toCopy.fUpperLimit)
  ,fStepSize(toCopy.fStepSize)
  ,fNumberOfSteps(toCopy.fNumberOfSteps)
  ,fStepVar(toCopy.fStepVar)
{
  // Copy constructor
  if(toCopy.fFormat) // when toCopy.fFormat is non-NULL
    ReadFormatString(toCopy.fFormat);
}

//_____________________________________________________________________
void Kinematics::InitializeArrays()
{
  // Resize all vector members to fNVars and 
  // assume the independent variables to be constant.

  fIsVar.resize(fNVars);
  fLowerLimit.resize(fNVars);
  fUpperLimit.resize(fNVars);
  fStepSize.resize(fNVars);
  fNumberOfSteps.resize(fNVars);
  fStepVar.resize(fNVars);

  for(int i=0; i<fNVars; ++i)
    {
      fIsVar[i] = false;
      fLowerLimit[i] = fUpperLimit[i] = *fVar[i];
      fStepSize[i] = 0.0;
      fNumberOfSteps[i] = 1;
      fStepVar[i] = 0;
    }
}

//_____________________________________________________________________
Kinematics* Kinematics::Clone() const
{
  // Virtual copy constructor
  return new Kinematics(*this);
}

//_____________________________________________________________________
Kinematics::~Kinematics()
{
  // Destructor
  delete[] fFormat;
}

//_____________________________________________________________________
Kinematics& Kinematics::operator=(const Kinematics& toCopy)
{
  // Assignment
  if( this!=&toCopy ) { // avoid self-assignment

    fIsospin = toCopy.fIsospin;
    fNVars = toCopy.fNVars;
    fMp = toCopy.fMp;
    fMk = toCopy.fMk;
    fMy = toCopy.fMy;
    ReadFormatString(toCopy.fFormat);

    fWlab = toCopy.fWlab;
    fWcm = toCopy.fWcm;
    fKlab = toCopy.fKlab;
    fKcm = toCopy.fKcm;
    fPk = toCopy.fPk;
    fPklab = toCopy.fPklab;
    fCosthkcm = toCopy.fCosthkcm;
    fQsquared = toCopy.fQsquared;
    fXb = toCopy.fXb;
    fW = toCopy.fW;
    fS = toCopy.fS;
    fT = toCopy.fT;
    fU = toCopy.fU;
    fPhi = toCopy.fPhi;
    fPhiMin = toCopy.fPhiMin;
    fIsPhysical = toCopy.fIsPhysical;
    fNrOfPhysicals = toCopy.fNrOfPhysicals;

    fIsVar = toCopy.fIsVar;
    fLowerLimit = toCopy.fLowerLimit;
    fUpperLimit = toCopy.fUpperLimit;
    fStepSize = toCopy.fStepSize;
    fNumberOfSteps = toCopy.fNumberOfSteps;
    fStepVar = toCopy.fStepVar;
  
  }
  
  return *this;
}

//_____________________________________________________________________
void Kinematics::SetIsospin(int isospin)
{
  // Change isospin channel. Kinematics will immediately be updated.
  //
  // List of known isospin channels:
  //   (1)   ===>   g + p   ->  K+ + L0
  //   (2)   ===>   g + p   ->  K+ + S0
  //   (3)   ===>   g + p   ->  K0 + S+
  //   (4)   ===>   g + n   ->  K0 + L0
  //   (5)   ===>   g + n   ->  K0 + S0
  //   (6)   ===>   g + n   ->  K+ + S-
  //   (7)   ===>   g + p   ->  P0 + p 
  //   (8)   ===>   g + p   ->  P+ + n 
  //   (9)   ===>   g + n   ->  P0 + n 
  //   (10)  ===>   g + n   ->  P- + p 
  //   (11)  ===>   K- + p  ->  g  + L0
  //   (12)  ===>   K- + p  ->  g  + S0

  if( ((isospin==11 || isospin==12) && fIsospin<11) ||
      (isospin<11 && (fIsospin==11 || fIsospin==12)) ) {
    cerr << "WARNING in Kinematics::SetIsospin(int): "
	 << "Format string for current isospin channel "
	 << fIsospin << " can't work for requested isospin channel "
	 << isospin << ". Ignoring request!\n";
    return;
  }
  
  ChangeIsospinChannel(isospin);
  UpdateKinematics();
}

//_____________________________________________________________________
void Kinematics::ChangeIsospinChannel(int isospin)
{
  // Set the particle masses according to the isospin channel

  /*   (1)   ===>   g + p   ->  K+ + L0
   *   (2)   ===>   g + p   ->  K+ + S0
   *   (3)   ===>   g + p   ->  K0 + S+
   *   (4)   ===>   g + n   ->  K0 + L0
   *   (5)   ===>   g + n   ->  K0 + S0
   *   (6)   ===>   g + n   ->  K+ + S-
   *   (7)   ===>   g + p   ->  P0 + p
   *   (8)   ===>   g + p   ->  P+ + n
   *   (9)   ===>   g + n   ->  P0 + n
   *   (10)  ===>   g + n   ->  P- + p
   *   (11)  ===>   K- + p  ->  g  + L0
   *   (12)  ===>   K- + p  ->  g  + S0
   *
   * This implies changing the masses of the target
   * and outgoing meson and hyperon.
   */

  fIsospin = isospin;

  switch( isospin ) 
    {
    case 1:
      fMp = nucqcd::mass_p;
      fMk = nucqcd::mass_kp;
      fMy = nucqcd::mass_lambda;
      break;
    case 2:
      fMp = nucqcd::mass_p;
      fMk = nucqcd::mass_kp;
      fMy = nucqcd::mass_sigma0;
      break;
    case 3:
      fMp = nucqcd::mass_p;
      fMk = nucqcd::mass_k0;
      fMy = nucqcd::mass_sigmap;
      break;
    case 4:
      fMp = nucqcd::mass_n;
      fMk = nucqcd::mass_k0;
      fMy = nucqcd::mass_lambda;
      break;
    case 5:
      fMp = nucqcd::mass_n;
      fMk = nucqcd::mass_k0;
      fMy = nucqcd::mass_sigma0;
      break;
    case 6:
      fMp = nucqcd::mass_n;
      fMk = nucqcd::mass_kp;
      fMy = nucqcd::mass_sigmam;
      break;
    case 7:
      fMp = nucqcd::mass_p;
      fMk = nucqcd::mass_pi0;
      fMy = nucqcd::mass_p;
      break;
    case 8:
      fMp = nucqcd::mass_p;
      fMk = nucqcd::mass_pi;
      fMy = nucqcd::mass_n;
      break;
    case 9:
      fMp = nucqcd::mass_n;
      fMk = nucqcd::mass_pi0;
      fMy = nucqcd::mass_n;
      break;
    case 10:
      fMp = nucqcd::mass_n;
      fMk = nucqcd::mass_pi;
      fMy = nucqcd::mass_p;
      break;
    case 11:
      fMp = nucqcd::mass_p;
      fMk = nucqcd::mass_kp;
      fMy = nucqcd::mass_lambda;
      break;
    case 12:
      fMp = nucqcd::mass_p;
      fMk = nucqcd::mass_kp;
      fMy = nucqcd::mass_sigma0;
      break;
    default:
      cerr << "ERROR in Kinematics::ChangeIsospinChannel(int):\n"
	   << "Isospin channel " << isospin << " is not implemented!\n";
      break;
    }  
  
  // Number of physical points may change
  fNrOfPhysicals = -1;
}

}  // namespace nucqcd

