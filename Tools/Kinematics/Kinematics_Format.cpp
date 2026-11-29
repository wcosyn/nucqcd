/*
 * Kinematics_Format.cpp
 * Kinematics: the format string (SetFormat, ReadFormatString), the variable names and SetVar/GetVar
 * Part of the implementation of the class(es) of Kinematics.cpp, split from it in 2026-11 (the functions were moved verbatim).
 */

#include <iostream>
#include <Tools/Core/ErrorMessage.hpp>
#include <iomanip>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <Tools/Core/StringUtil.hpp>
#include <Tools/Kinematics/Kinematics.hpp>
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

//_____________________________________________________________________
void Kinematics::SetFormat(const char* format)
{
  /* Begin_Html
     The user needs to specify 2, 3 or 4 variables to unambiguously fix the kinematics.
     Obviously, he/she needs to make sure the variables of choice are independent.
     Kinematics needs:
     <ul>
     <li> 1 energy variable
     <li> 1 angular variable
     <li> photon's virtuality Q<sup>2</sup> <i>(optional)</i>
     <li> Angle &Phi; between lepton and reaction plane <i>(optional)</i>
     </ul>
     <p>
     The 2, 3 or 4 independent variables are set by providing a ':' separated list of variables.
     In case Q<sup>2</sup> and/or &Phi; are not listed as independent variables, they are set to
     zero.
     <p>
     Below is a list of the 'code names' of variables:
     <table>
     <tr><td>Q<sup>2</sup></td><td><tt>qsquared</tt></td></tr>
     <tr><td>&Phi;</td><td><tt>phi</tt></td></tr>
     <tr><td>photon energy (LAB)</sub></td><td><tt>wlab</tt></td></tr>
     <tr><td>photon momentum (LAB)</td><td><tt>klab</tt></td></tr>
     <tr><td>photon energy (CM)</td><td><tt>wcm</tt></td></tr>
     <tr><td>photon momentum (CM)</td><td><tt>kcm</tt></td></tr>
     <tr><td>kaon momentum (LAB)</td><td><tt>pklab</tt></td></tr>
     <tr><td>kaon momentum (CM)</td><td><tt>pk</tt> or <tt>pkcm</tt></td></tr>
     <tr><td>kaon scattering angle (CM)</td><td><tt>costhkcm</tt></td></tr>
     <tr><td>invariant mass</td><td><tt>w</tt></td></tr>
     <tr><td>Mandelstam s</td><td><tt>s</tt></td></tr>
     <tr><td>Mandelstam t</td><td><tt>t</tt></td></tr>
     <tr><td>Mandelstam u</td><td><tt>u</tt></td></tr>
     <tr><td>Bjorken x</td><td><tt>xb</tt></td></tr>
     </table>
     <p>
     Attention! Calling this function will fix the kinematics in its current
     state. All variables will be fixed.
     End_Html */

  if(!IsFixed()) {
    cout << "INFO in Kinematics::SetFormat(const char*): "
	 << "Fixing all variables.\n";
    for(int i=0; i<fNVars; ++i)
      FixVariable(i+1);
  }

  ReadFormatString(format);
  
  // Finally, we reset all the arrays
  InitializeArrays();
}

//_____________________________________________________________________
void Kinematics::ReadFormatString(const std::string& format)
{
  // Process the format string
  //
  // The number of independent variables can change. It is advised
  // to re-initialize the member arrays.
  //
  // In case Q^2 and/or phi are not listed as independent variables, 
  // they are set to zero.

  // Store format in Kinematics::fFormat
  // Read Kinematics::fFormat and let fVar[] point
  // to the 2, 3 or 4 independent kinematical points as specified
  // by the user.
  // Check that the choosen variables make sense.

  // fFormat holds at most 99 characters plus the terminating NUL (see below)
  if( format.size() >= 100 )
    throw std::length_error(std::string("Kinematics::ReadFormatString: format string '")
                            + format + "' is longer than 99 characters");

  // Tokenize the format string
  // (empty tokens are left out, as with ROOT's Tokenize before 2026-11)
  const std::vector<std::string> listOfTokens = nucqcd::split(format, ':');
  const int nvars = listOfTokens.size();

  // and check the number of variables
  // (until 2026-11 this read (fNVars<2) && (fNVars>4), which is never true, and stopped with an
  // assert, which does nothing in release builds)
  if( (nvars<2) || (nvars>4) ) {
    throw std::invalid_argument(std::string("Kinematics::ReadFormatString: format string '")
                                + format + "' should provide 2, 3 or 4 independent variables: "
                                + "\"var1:var2[:var3[:var4]]\"");
  }
  fNVars = nvars;

  // allocate memory for fFormat and fVar
  if(!fFormat) fFormat = new char[100];
  fVar.resize( fNVars );

  // Put format string in member and in temporary *char.
  std::strcpy(fFormat,format.c_str());
  
  // Loop over all tokens
  // and determine independent kinematic variables
  int qsqCount=0, energyCount=0, angleCount=0, phiCount=0; // count type of variables

  for(int itoken=0; itoken<fNVars; ++itoken)
    {
      const std::string &token = listOfTokens[itoken];

      if( nucqcd::iequals(token,"wlab") ) {
	fVar[itoken] = fEVar = &fWlab;
	++energyCount;
      }
      else if( nucqcd::iequals(token,"costhkcm") ) {
	fVar[itoken] = fAVar = &fCosthkcm;
	++angleCount;
      }
      else if( nucqcd::iequals(token,"qsquared") ) {
	fVar[itoken] = &fQsquared;
	++qsqCount;
      }
      else if( nucqcd::iequals(token,"w") ) {
	fVar[itoken] = fEVar = &fW;
	++energyCount;
      }
      else if( nucqcd::iequals(token,"s") ) {
	fVar[itoken] = fEVar = &fS;
	++energyCount;
      }
      else if( nucqcd::iequals(token,"t") ) {
	fVar[itoken] = fAVar = &fT;
	++angleCount;
      }
      else if( nucqcd::iequals(token,"wcm") ) {
	fVar[itoken] = fEVar = &fWcm;
	++energyCount;
      }
      else if( nucqcd::iequals(token,"klab") ) {
	fVar[itoken] = fEVar = &fKlab;
	++energyCount;
      }
      else if( nucqcd::iequals(token,"kcm") ) {
	fVar[itoken] = fEVar = &fKcm;
	++energyCount;
      }
      else if( nucqcd::iequals(token,"pk") ) {
	fVar[itoken] = fEVar = &fPk;
	++energyCount;
      }
      else if( nucqcd::iequals(token,"pkcm") ) {
	fVar[itoken] = fEVar = &fPk;
	++energyCount;
      }
      else if( nucqcd::iequals(token,"pklab") ) {
	//hacked by me, coz I use pklab as an angle variable!!!
	fVar[itoken] = fAVar = &fPklab;
	++angleCount;
      }
      else if( nucqcd::iequals(token,"u") ) {
	fVar[itoken] = fAVar = &fU;
	++angleCount;
      }
      else if( nucqcd::iequals(token,"xb") ) {
	fVar[itoken] = fEVar = &fXb;
	++energyCount;
      }
      else if( nucqcd::iequals(token,"phi") ) {
	fVar[itoken] = &fPhi;
	++phiCount;
      }
      else {
	fVar[itoken] = NULL;
	throw std::invalid_argument(nucqcd::ErrorMessage() << "ERROR in  Kinematics::ReadFormatString(const std::string&):\n"
	     << "Kinematic variable \"" << token << "\" unknown!");
      }
    }  // end loop over tokens

  // Check whether the user provided a meaningful format string
  // First the optional arguments: Q^2 and phi (set them to zero when necessary)
  if( fNVars == 3 ) {
    if( qsqCount != 1 ) {
      if( phiCount != 1 ) {
	throw std::invalid_argument(nucqcd::ErrorMessage() << "ERROR in Kinematics::ReadFormatString(const std::string&):\n"
	     << "The angle phi or Q^2 need to be one of the 3 independent kinematic variables!");
      }
      else {
	fQsquared = 0.;
      }
    }
    else {
      if( phiCount == 1 ) {
	throw std::invalid_argument(nucqcd::ErrorMessage() << "ERROR in Kinematics::ReadFormatString(const std::string&):\n"
	     << "The angle phi and Q^2 cannot simultaneously be one of the 3 independent kinematic variables!");
      }
      else {
	fPhi = 0.;
      }
    }
  }
  else if( fNVars == 4 && qsqCount != 1 && phiCount != 1 ) {
    throw std::invalid_argument(nucqcd::ErrorMessage() << "ERROR in Kinematics::ReadFormatString(const std::string&):\n"
	 << "The angle phi and Q^2 need to be one of the 4 independent kinematic variables!");
  }
  else {
    fQsquared = fPhi = 0.;
  }

  // Check for 1 and only 1 energy variable
  if( energyCount == 0 ) {
    throw std::invalid_argument(nucqcd::ErrorMessage() << "ERROR in Kinematics::ReadFormatString(const std::string&):\n"
	 << "wlab/wcm/klab/kcm/pk/pklab/w/s/xb needs to be one of " << fNVars
	 << " independent kinematic variables."); }
  else if( energyCount != 1 ) {
    throw std::invalid_argument(nucqcd::ErrorMessage() << "ERROR in Kinematics::ReadFormatString(const std::string&):\n"
	 << "Only one of following kinematic variables can be independent: "
	 << "wlab/wcm/klab/kcm/pk/pklab/w/s/xb.");
  }

  // Check for 1 and only 1 angular variable
  if( angleCount == 0 ) {
    throw std::invalid_argument(nucqcd::ErrorMessage() << "ERROR in Kinematics::ReadFormatString(const std::string&):\n"
	 << "costhkcm/t/u needs to be one of " << fNVars
	 << " independent kinematic variables."); }
  else if( angleCount != 1 ) {
    throw std::invalid_argument(nucqcd::ErrorMessage() << "ERROR in Kinematics::ReadFormatString(const std::string&):\n"
	 << "Only one of following kinematic variables can be independent: "
	 << "costhkcm/t/u.");
  }

  // Some variables are not possible for certain isospin channels
  if( fIsospin == 11 || fIsospin == 12 ) {
    if( fEVar==&fKlab || fEVar==&fWlab || fEVar==&fXb ) {
      throw std::invalid_argument(nucqcd::ErrorMessage() << "ERROR in  Kinematics::ReadFormatString(const std::string&):\n"
	   << "Kinematic variable wlab/klab/xb is not allowed "
	   << "as independent variable in radiative capture kinematics!");
    }
  }
  else {
    if( fEVar==&fPk || fEVar==&fPklab ) {
      throw std::invalid_argument(nucqcd::ErrorMessage() << "ERROR in  Kinematics::ReadFormatString(const std::string&):\n"
	   << "Kinematic variable pk/pkcm/pklab is not allowed "
	   << "as independent variable in EM meson production!");
    }
  }
}

//_____________________________________________________________________
std::string Kinematics::GetVarName(int varNumber) const
{
  // Returns the name of the 'varNumber'th independent variable 
  // as specified in the format string.

  // First we do some checks
  if( varNumber<1 || varNumber>fNVars ) {
    cerr << "ERROR in Kinematics::GetVarName(int):\n"
	 << "Index out-of-bounds!\n";
    return std::string();
  }

  if( fVar.size()==0 ) {
    cerr << "ERROR in Kinematics::GetVarName(int):\n"
	 << "Independent kinematic variables have not been initialized!\n";
    return std::string();
  }

  std::string varName;
  
  // Lookup name
  if( fVar[varNumber-1] == &fWlab )
    varName = "wlab";
  else if( fVar[varNumber-1] == &fWcm )
    varName = "wcm";
  else if( fVar[varNumber-1] == &fKlab )
    varName = "klab";
  else if( fVar[varNumber-1] == &fKcm )
    varName = "kcm";
  else if( fVar[varNumber-1] == &fPk )
    varName = "pk";
  else if( fVar[varNumber-1] == &fPklab )
    varName = "pklab";
  else if( fVar[varNumber-1] == &fCosthkcm )
    varName = "costhkcm";
  else if( fVar[varNumber-1] == &fQsquared )
    varName = "qsquared";
  else if( fVar[varNumber-1] == &fW )
    varName = "w";
  else if( fVar[varNumber-1] == &fS )
    varName = "s";
  else if( fVar[varNumber-1] == &fT )
    varName = "t";
  else if( fVar[varNumber-1] == &fU )
    varName = "u";
  else if( fVar[varNumber-1] == &fXb )
    varName = "xb";
  else if( fVar[varNumber-1] == &fPhi )
    varName = "phi";
  else {
    cerr << "Error in Kinematics::GetVarName(int):\n"
	 << "Kinematics::fVar[" << varNumber-1 << "] "
	 << "points to unknown variable.\n";
  }

  return varName;
}

//_____________________________________________________________________
void Kinematics::SetVar(int varNumber, double value)
{
  // Set the value of the 'varNumber'th independent variable given
  // in the format string.
  // This function can't be called when a range has been given to
  // this variable.

  if( varNumber<1 || varNumber>fNVars )
    cerr << "ERROR in Kinematics::SetVar(int,double): "
	 << "Index out-of-bounds!\n";

  else if( fVar.size()==0 )
    cerr << "ERROR in Kinematics::SetVar(int,double): "
	 << "Independent kinematic variables have not been initialized!\n";
    
  else if( fIsVar[varNumber-1] )
    cerr << "ERROR in Kinematics::SetVar(int,double): "
	 << "This method can not be used because the variable is not fixed.\n";

  else {
    fLowerLimit[varNumber-1] = value;
    fUpperLimit[varNumber-1] = value;
    GoTo(0);
    fNrOfPhysicals = -1; // Number of physical points may change
  }
}

//_____________________________________________________________________
void Kinematics::SetPhiLimits(double phiMin, double phiMax)
{
  // Set fPhi = phiMax and fPhiMin = fMin, and fix the variable fPhi

  if(phiMin == phiMax)
    cerr << "ERROR in Kinematics::SetPhiLimits(double,double): "
	 << "Upper and lower limit for phi are the same.\n";

  else if(phiMin > phiMax)
    cerr << "ERROR in Kinematics::SetPhiLimits(double,double): "
	 << "phiMax has to be larger than phiMin.\n";

  else
    {
      int i = 1;
      while(i <= fNVars && GetVarName(i) != "phi")
	i++;

      if(i != fNVars + 1)
	{
	  SetVar(i,phiMax);
	  FixVariable(i);
	}
      else
	fPhi = phiMax;
      
      fPhiMin = phiMin;
    }
}

//_____________________________________________________________________
double Kinematics::GetVar(int varNumber) const
{
  // Returns the current value of the 'varNumber'th independent
  // variable as specified in the format string.

  // First we do some checks
  if( varNumber<1 || varNumber>fNVars ) {
    cerr << "ERROR in Kinematics::GetVar(int):\n"
	 << "Index out-of-bounds!\n";
    return -1e16;
  }

  if( fVar.size()==0 ) {
    cerr << "ERROR in Kinematics::GetVar(int):\n"
	 << "Independent kinematic variables have not been initialized!\n";
    return -1e16;
  }

  return *fVar[varNumber-1];
  
}


}  // namespace nucqcd
