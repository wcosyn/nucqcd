/*
 * Kinematics_Update.cpp
 * Kinematics: UpdateKinematics, the variable arrays, printing and help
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
void Kinematics::UpdateKinematics()
{
  // Solve the kinematics!

  // The kinematics for radiative capture (iso 11 & 12) and
  // EM meson production ( iso 1 - 10 ) need to be solved separately.

  if( fIsospin==11 || fIsospin==12) { // radiative capture

    // photon should be real!
    if( fQsquared!=0.0 ) {
      throw std::invalid_argument(nucqcd::ErrorMessage() << "ERROR in Kinematics::UpdateKinematics(): "
	   << "In radiative capture, the emitted photon is real!");
    }

    // Determine all energy variables 
    if( fEVar == &fW ) {
      fS = fW*fW;
      fPklab = sqrt(pow((fS - fMk*fMk - fMp*fMp)/(2.*fMp),2) - fMk*fMk);
      fPk = fMp*fPklab/fW;
      fWcm = fKcm = fW/2. - fMy*fMy/2./fW;
      fWlab = fKlab = fWcm/fW*(fMp+fPklab+sqrt(fPklab*fPklab+fMk*fMk));
    }
    if( fEVar == &fS ) {
      fW = sqrt(fS);
      fPklab = sqrt(pow((fS - fMk*fMk - fMp*fMp)/(2.*fMp),2) - fMk*fMk);
      fPk = fMp*fPklab/fW;
      fWcm = fKcm = fW/2. - fMy*fMy/2./fW;
      fWlab = fKlab = fWcm/fW*(fMp+fPklab+sqrt(fPklab*fPklab+fMk*fMk));
    }
    else if( fEVar == &fPk ) {
      fW = sqrt(fPk*fPk+fMk*fMk) + sqrt(fPk*fPk+fMp*fMp);
      fS = fW*fW;
      fPklab = fW*fPk/fMp;
      fWcm = fKcm = fW/2. - fMy*fMy/2./fW;
      fWlab = fKlab = fWcm/fW*(fMp+fPklab+sqrt(fPklab*fPklab+fMk*fMk));      
    }
    else if( fEVar == &fPklab ) {
      fS = fMk*fMk + fMp*fMp + 2.*fMp*sqrt(fPklab*fPklab+fMk*fMk);
      fW = sqrt(fS);
      fPk = fMp*fPklab/fW;
      fWcm = fKcm = fW/2. - fMy*fMy/2./fW;
      fWlab = fKlab = fWcm/fW*(fMp+fPklab+sqrt(fPklab*fPklab+fMk*fMk));
    }
    else if( fEVar == &fWcm ) {
      fKcm = fWcm;
      fW = fWcm + sqrt(fWcm*fWcm+fMy*fMy);
      fS = fW*fW;
      fPklab = sqrt(pow((fS - fMk*fMk - fMp*fMp)/(2.*fMp),2) - fMk*fMk);
      fPk = fMp*fPklab/fW;
      fWlab = fKlab = fWcm/fW*(fMp+fPklab+sqrt(fPklab*fPklab+fMk*fMk));
    }
    else if( fEVar == &fKcm ) {
      fWcm = fKcm;
      fW = fWcm + sqrt(fWcm*fWcm+fMy*fMy);
      fS = fW*fW;
      fPklab = sqrt(pow((fS - fMk*fMk - fMp*fMp)/(2.*fMp),2) - fMk*fMk);
      fPk = fMp*fPklab/fW;
      fWlab = fKlab = fWcm/fW*(fMp+fPklab+sqrt(fPklab*fPklab+fMk*fMk));
    }
    fXb = 0.;

    if( fPk<0. || fWcm<0. || fWlab<0. )
      fIsPhysical = false;
    else
      fIsPhysical = true;

    // Determine the angular variables
    if( fAVar == &fCosthkcm ) {
      fT = fMk*fMk -2.0*fWcm*sqrt(fPk*fPk+fMk*fMk) + 2.0*fPk*fKcm*fCosthkcm;
      fU = fMy*fMy +fMk*fMk -2.0*sqrt(fKcm*fKcm+fMy*fMy)*sqrt(fPk*fPk+fMk*fMk) 
	- 2.0*fPk*fKcm*fCosthkcm;
    }
    else if( fAVar == &fT ) {
      fCosthkcm = ( fT + 2.0*fWcm*sqrt(fPk*fPk+fMk*fMk) - fMk*fMk )
	/ 2.0 / fPk / fKcm;
      fU = fMy*fMy +fMk*fMk -2.0*sqrt(fKcm*fKcm+fMy*fMy)*sqrt(fPk*fPk+fMk*fMk) 
	- 2.0*fPk*fKcm*fCosthkcm;
    }
    else {
      fCosthkcm = ( fU + 2.0*sqrt(fKcm*fKcm+fMy*fMy)*sqrt(fPk*fPk+fMk*fMk)
		    - fMy*fMy - fMk*fMk ) / 2. / fPk / fKcm;
      fT = fMk*fMk -2.0*fWcm*sqrt(fPk*fPk+fMk*fMk) + 2.0*fPk*fKcm*fCosthkcm;
    }

    // Check whether kinematics lie on the physical plane
    if( std::fabs(fCosthkcm) <= 1.0 )
      fIsPhysical = true && fIsPhysical;
    else if( std::fabs(fCosthkcm)-1.0 < Underflow() ) {
      fIsPhysical = true && fIsPhysical;
      fCosthkcm = ( fCosthkcm>0.0 ? 1.0 : -1.0 );
    }
    else
      fIsPhysical = false;

  } // end radiative capture

  else { // meson production

    // Determine all energy variables (s and wlab first)
    if( fEVar == &fWlab ) {
      fS = fMp*fMp + 2.0 * fMp * fWlab - fQsquared;
      fW = sqrt(fS);
      fKlab = sqrt(fWlab*fWlab + fQsquared);
      fWcm = (fWlab*fMp-fQsquared)/sqrt(fMp*fMp+2.0*fWlab*fMp-fQsquared);
      fKcm = sqrt( fWcm*fWcm + fQsquared );
      fXb = fQsquared / 2. / fMp / fWlab;
    }
    else if( fEVar == &fXb ) {
      fWlab = fQsquared / 2. / fMp / fXb;
      fS = fMp*fMp + 2.0 * fMp * fWlab - fQsquared;
      fW = sqrt(fS);
      fKlab = sqrt(fWlab*fWlab + fQsquared);
      fWcm = (fWlab*fMp-fQsquared)/sqrt(fMp*fMp+2.0*fWlab*fMp-fQsquared);
      fKcm = sqrt( fWcm*fWcm + fQsquared );
    }
    else if( fEVar == &fW ) {
      fS = fW*fW;
      fWlab = ( fS + fQsquared - fMp*fMp ) / 2.0 / fMp;
      fKlab = sqrt(fWlab*fWlab + fQsquared);
      fWcm = (fWlab*fMp-fQsquared)/sqrt(fMp*fMp+2.0*fWlab*fMp-fQsquared);
      fKcm = sqrt(fWcm*fWcm + fQsquared);
      fXb = fQsquared / 2. / fMp / fWlab;
    }
    else if( fEVar == &fS ) {
      fWlab = ( fS + fQsquared - fMp*fMp ) / 2.0 / fMp;
      fW = sqrt(fS);
      fWcm = (fWlab*fMp-fQsquared)/sqrt(fMp*fMp+2.0*fWlab*fMp-fQsquared);
      fKcm = sqrt( fWcm*fWcm + fQsquared );
      fKlab = sqrt(fWlab*fWlab + fQsquared);
      fXb = fQsquared / 2. / fMp / fWlab;
    }
    else if( fEVar == &fWcm ) {
      fS = std::pow( fWcm + sqrt(fWcm*fWcm+fQsquared+fMp*fMp) ,2.0);
      fWlab = ( fS + fQsquared - fMp*fMp ) / 2.0 / fMp;
      fW = sqrt(fS);
      fKcm = sqrt( fWcm*fWcm + fQsquared );
      fKlab = sqrt(fWlab*fWlab + fQsquared);
      fXb = fQsquared / 2. / fMp / fWlab;
    }
    else if( fEVar == &fKlab ) {
      fWlab = sqrt( fKlab*fKlab - fQsquared );
      fS = fMp*fMp + 2.0 * fMp * fWlab - fQsquared;
      fW = sqrt(fS);
      fWcm = (fWlab*fMp-fQsquared)/sqrt(fMp*fMp+2.0*fWlab*fMp-fQsquared);
      fKcm = sqrt( fWcm*fWcm + fQsquared );
      fXb = fQsquared / 2. / fMp / fWlab;
    }
    else if( fEVar == &fKcm ) {
      fS = std::pow( sqrt(fKcm*fKcm-fQsquared) + sqrt(fKcm*fKcm+fMp*fMp) ,2.0);
      fWlab = ( fS + fQsquared - fMp*fMp ) / 2.0 / fMp;
      fW = sqrt(fS);
      fWcm = (fWlab*fMp-fQsquared)/sqrt(fMp*fMp+2.0*fWlab*fMp-fQsquared);
      fKlab = sqrt(fWlab*fWlab + fQsquared);
      fXb = fQsquared / 2. / fMp / fWlab;
    }

    // Determine pk
    double ek = (fW + (fMk*fMk-fMy*fMy)/fW)/2.;

    if( ek>fMk ) {
      fIsPhysical = true;
      fPk = sqrt(ek*ek-fMk*fMk);
    }
    else {
      fIsPhysical = false;
      fPk = -1.;
    }

    if(fAVar == &fPklab){
      fPYlab = sqrt(pow(fWlab+fMp-sqrt(fMk*fMk+fPklab*fPklab),2.)-fMy*fMy);
      fCosthYlab = (fPklab*fPklab-fPYlab*fPYlab-fKlab*fKlab)/(-2.*fPYlab*fKlab);
      fCosthklab = (fPYlab*fPYlab-fPklab*fPklab-fKlab*fKlab)/(-2.*fPklab*fKlab);
      fT = -fQsquared+fMk*fMk-2.*fWlab*sqrt(fPklab*fPklab+fMk*fMk) + 2.*fPklab*fKlab*fCosthklab;
      fU = -fQsquared+fMy*fMy-2.*fWlab*sqrt(fPYlab*fPYlab+fMy*fMy) + 2.*fPYlab*fKlab*fCosthYlab;
      fCosthkcm = (fT-(fMk*fMk - fQsquared -2.0*fWcm*sqrt(fPk*fPk+fMk*fMk)))/ 2.0 / fPk / fKcm;
      
    }
    else{
      // Determine the angular variables
      if( fAVar == &fCosthkcm ) {
	fT = fMk*fMk - fQsquared -2.0*fWcm*sqrt(fPk*fPk+fMk*fMk) + 2.0*fPk*fKcm*fCosthkcm;
	fU = fMy*fMy - fQsquared -2.0*fWcm*sqrt(fPk*fPk+fMy*fMy) - 2.0*fPk*fKcm*fCosthkcm;
      }
      else if( fAVar == &fT ) {
	fCosthkcm = ( fT + fQsquared + 2.0*fWcm*sqrt(fPk*fPk+fMk*fMk) - fMk*fMk )
	  / 2.0 / fPk / fKcm;
	fU = fMp*fMp + fMk*fMk + fMy*fMy - fQsquared - fS -fT;
      }
      else {
	fT = fMp*fMp + fMk*fMk + fMy*fMy - fQsquared - fS -fU;
	fCosthkcm = ( fT + fQsquared + 2.0*fWcm*sqrt(fPk*fPk+fMk*fMk) - fMk*fMk )
	  / 2.0 / fPk / fKcm;
      }
    
      // Determine kaon momentum in LAB frame by boosting know kaon cm energy to lab
      fPklab = sqrt(pow(((fWlab+fMp)*sqrt(fPk*fPk+fMk*fMk)+fKlab*fPk*fCosthkcm)/fW,2)-fMk*fMk);
      fPYlab = sqrt(pow(fWlab+fMp-sqrt(fMk*fMk+fPklab*fPklab),2.)-fMy*fMy);
      fCosthYlab = (fPklab*fPklab-fPYlab*fPYlab-fKlab*fKlab)/(-2.*fPYlab*fKlab);
      fCosthklab = (fPYlab*fPYlab-fPklab*fPklab-fKlab*fKlab)/(-2.*fPklab*fKlab);
    }
    if( std::fabs(fCosthkcm) <= 1.0 )
      fIsPhysical = true && fIsPhysical;
    else if( std::fabs(fCosthkcm)-1.0 < nucqcd::strange_underflow ) {
      fIsPhysical = true && fIsPhysical;
      fCosthkcm = ( fCosthkcm>0.0 ? 1.0 : -1.0 );
    }
    else
      fIsPhysical = false;

    
  } // end meson production

}

//_____________________________________________________________________
double* Kinematics::GetVarArray(const std::string& variable) const
{
  // Return an array of the variable of type 'variable'. The variable can effectively
  // by any one for which their exists a getter. It need not be listed in the info
  // for SetFormat(const char*), eg. pklab.
  //
  // The returned pointer has a size GetNumberOfSteps() and is owned by the user.
  Kinematics tk(*this); // temporary copy
  double(Kinematics::*ptrToVarGetter)() const; // pointer to Kinematics getters

  // Assign the correct Getter
  if( (variable=="wlab") ) {
    ptrToVarGetter = &Kinematics::GetWlab;
  }
  else if( (variable=="costhkcm") ) {
    ptrToVarGetter = &Kinematics::GetCosthkcm;
  }
  else if( (variable=="qsquared") ) {
    ptrToVarGetter = &Kinematics::GetQsquared;
  }
  else if( (variable=="w") ) {
    ptrToVarGetter = &Kinematics::GetW;
  }
  else if( (variable=="s") ) {
    ptrToVarGetter = &Kinematics::GetS;
  }
  else if( (variable=="t") || 
	   (variable=="-t") ) {
    ptrToVarGetter = &Kinematics::GetT;
  }
  else if( (variable=="wcm") ) {
    ptrToVarGetter = &Kinematics::GetWcm;
  }
  else if( (variable=="klab") ) {
    ptrToVarGetter = &Kinematics::GetKlab;
  }
  else if( (variable=="kcm") ) {
    ptrToVarGetter = &Kinematics::GetKcm;
  }
  else if( (variable=="pk") ) {
    ptrToVarGetter = &Kinematics::GetPk;
  }
  else if( (variable=="pkcm") ) {
    ptrToVarGetter = &Kinematics::GetPk;
  }  
  else if( (variable=="pklab") ) {
    ptrToVarGetter = &Kinematics::GetPklab;
  }
  else if( (variable=="u") ) {
    ptrToVarGetter = &Kinematics::GetU;
  }
  else if( (variable=="xb") ) {
    ptrToVarGetter = &Kinematics::GetXb;
  }
  else if( (variable=="phi") ) {
    ptrToVarGetter = &Kinematics::GetPhi;
  }
  else {
    throw std::invalid_argument(nucqcd::ErrorMessage() << "ERROR in  Kinematics::GetVarArray(std::string): "
	 << "Kinematic variable \"" << variable << "\" unknown!");
  }

  double *array = new double[tk.GetNumberOfSteps()];
  
  // Fill the array
  for(int step=0; step<tk.GetNumberOfSteps(); ++step) {
    tk.GoTo(step);
    array[step] = (tk.*ptrToVarGetter)();
    if((variable=="-t")) array[step] *= -1.;
  }    

  return array;
}

//_____________________________________________________________________
double*  Kinematics::GetPhysicalVarArray(const std::string& variable) const
{
  // Return an array of the variable of type 'variable' in all physical points. 
  // The variable can effectively by any one for which their exists a getter. 
  // It need not be listed in the info for SetFormat(const char*), eg. pklab.
  //
  // The returned pointer has a size GetNumberOfPhysicalSteps() and is owned by the user.

  Kinematics tk(*this); // temporary copy
  double(Kinematics::*ptrToVarGetter)() const; // pointer to Kinematics getters

  // Assign the correct Getter
  if( (variable=="wlab") ) {
    ptrToVarGetter = &Kinematics::GetWlab;
  }
  else if( (variable=="costhkcm") ) {
    ptrToVarGetter = &Kinematics::GetCosthkcm;
  }
  else if( (variable=="qsquared") ) {
    ptrToVarGetter = &Kinematics::GetQsquared;
  }
  else if( (variable=="w") ) {
    ptrToVarGetter = &Kinematics::GetW;
  }
  else if( (variable=="s") ) {
    ptrToVarGetter = &Kinematics::GetS;
  }
  else if( (variable=="t")  || 
	   (variable=="-t") ) {
    ptrToVarGetter = &Kinematics::GetT;
  }
  else if( (variable=="wcm") ) {
    ptrToVarGetter = &Kinematics::GetWcm;
  }
  else if( (variable=="klab") ) {
    ptrToVarGetter = &Kinematics::GetKlab;
  }
  else if( (variable=="kcm") ) {
    ptrToVarGetter = &Kinematics::GetKcm;
  }
  else if( (variable=="pk") ) {
    ptrToVarGetter = &Kinematics::GetPk;
  }
  else if( (variable=="pkcm") ) {
    ptrToVarGetter = &Kinematics::GetPk;
  }  
  else if( (variable=="pklab") ) {
    ptrToVarGetter = &Kinematics::GetPklab;
  }
  else if( (variable=="u") ) {
    ptrToVarGetter = &Kinematics::GetU;
  }
  else if( (variable=="xb") ) {
    ptrToVarGetter = &Kinematics::GetXb;
  }
  else if( (variable=="phi") ) {
    ptrToVarGetter = &Kinematics::GetPhi;
  }
  else {
    throw std::invalid_argument(nucqcd::ErrorMessage() << "ERROR in  Kinematics::GetVarArray(std::string): "
	 << "Kinematic variable \"" << variable << "\" unknown!");
  }

  double *array = new double[tk.GetNumberOfPhysicalSteps()];
  
  // Fill the array
  int physicalStep = 0;
  for(int step=0; step<tk.GetNumberOfSteps(); ++step) {
    tk.GoTo(step);
    if(tk.IsPhysical()) {
      array[physicalStep++] = (tk.*ptrToVarGetter)();
      if((variable=="-t")) array[physicalStep-1] *= -1.;
    }
  }    

  return array;     
}

//_____________________________________________________________________
int Kinematics::GetNumberOfVariables() const
{
  // Determine how many variables are not fixed
  int nrOfVar = 0;
  for(int var=1; var<=fNVars; ++var)
    if( !IsFixed(var) ) ++nrOfVar;

  return nrOfVar;
}

//_____________________________________________________________________
void Kinematics::Print(const char* option) const
{
  // Print info about the object and the current kinematics.
  cout << "Kinematics"
       << "\n****************************************************\n"
       << "Point " << (fIsPhysical ? "on " : "out of ") << "physical plane\n\n"
       << "Q^2   =\t" << std::setw(12) << fQsquared            
       << "\t\tw_lab =\t" << std::setw(12) << fWlab
       << "\nW     =\t" << std::setw(12) << fW
       << "\t\tw_cm  =\t" << std::setw(12) << fWcm
       << "\ncos   =\t" << std::setw(12) << fCosthkcm
       << "\t\tk_lab =\t" << std::setw(12) << fKlab
       << "\ns     =\t" << std::setw(12) << fS
       << "\t\tk_cm  =\t" << std::setw(12) << fKcm
       << "\nt     =\t" << std::setw(12) << fT
       << "\t\tp_K   =\t" << std::setw(12) << fPk
       << "\nu     =\t" << std::setw(12) << fU
       << "\t\tphi   =\t" << std::setw(12) << fPhi
       << "\n****************************************************\n";
}

//_____________________________________________________________________
int Kinematics::VariableInfo() const
{
  // Print info about the range that has been given to the variables.
  cout << "Kinematics"
       << "\n****************************************************\n";

  for(int var=0; var<fNVars; ++var) {
    cout << var+1 << ": " << GetVarName(var+1) << " is ";

    if( fIsVar[var] )
      cout << "variable.\n"
	   << "   Range:\t\t" << fLowerLimit[var] << " <-> "
	   << fUpperLimit[var]
	   << "\n   Number of steps:\t" << fNumberOfSteps[var]
	   << "\n   Current step:\t" << GetStep(var+1) << "\n";

    else
      cout << "fixed.\n";
  }
  
  cout << "****************************************************\n";

  return GetNumberOfVariables();
}

//_____________________________________________________________________
bool Kinematics::operator==(const Kinematics& rhs) const
{
  // Evaluate whether both objects currently refer to the same point in the
  // kinematical plane.

  // when the objects are the same, the answer is trivial
  if( this==&rhs ) return true;

  // Each kinematic point is fixed by the isospin channel, 
  // the Mandelstam variables s and t and Q^2
  double key1[5] = {GetIsospin()*1., GetS(), GetT(), GetQsquared(), GetPhi()};
  double key2[5] = {rhs.GetIsospin()*1., rhs.GetS(), rhs.GetT(), rhs.GetQsquared(), rhs.GetPhi()};

  // We create a hash key using the function in the cachetools folder
  char hash1[sizeof(double)*5*2 + 1];
  char hash2[sizeof(double)*5*2 + 1];

  //doublestochar(5, key1, hash1);
  //doublestochar(5, key2, hash2);

  return !std::strcmp(hash1,hash2);
}

//_____________________________________________________________________
void Kinematics::Help()
{
  cout << "You seek help, young Padawan?\n"
       << "1) Open emacs\n"
       << "2) type Alt+x\n"
       << "3) type doctor\n"
       << "4) press return\n";
}


}  // namespace nucqcd
