/*
 * Kinematics_Stepping.cpp
 * Kinematics: ranges, fixed variables and stepping (SetVarRange, FixVariable, GoTo, Next, GetStep, ...)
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
double Kinematics::GetTMin() const
{
  // Returns the minimum value of -t.

  return fMk*fMk - fQsquared -2.0*fWcm*sqrt(fPk*fPk+fMk*fMk) + 2.0*fPk*fKcm;
}


//_____________________________________________________________________
void Kinematics::SetVarRange(int varNumber, double lowerLimit,
			      double upperLimit, int numberOfSteps)
{
  // Give independent variable number 'varNumber' a range in the 
  // interval [lowerLimit,upperLimit].

  // First we do some checks
  if( varNumber<1 || varNumber>fNVars )
    cerr << "ERROR in Kinematics::SetVarRange(int,double,double,int):\n"
	 << "Index out-of-bounds!\n";

  else if( fVar.size()==0 ) 
    cerr << "ERROR in Kinematics::SetVarRange(int,double,double,int)\n"
	 << "Independent kinematic variables have not been initialized!\n";

  else if( numberOfSteps<2 )
    cerr << "ERROR in Kinematics::SetVarRange(int,double,double,int)\n"
	 << "Number of steps need to be >=2.\n";

  else {
    fIsVar[varNumber-1] = true;

    // Set limits
    fLowerLimit[varNumber-1] = lowerLimit;
    fUpperLimit[varNumber-1] = upperLimit;

    // Set number of steps
    fNumberOfSteps[varNumber-1] = numberOfSteps;

    // Calculate stepsize
    fStepSize[varNumber-1] = (upperLimit-lowerLimit) / ((numberOfSteps-1)*1.0);

    // Go to first step
    GoTo(0);
    
    // Number of physical points may change
    fNrOfPhysicals = -1;
  }
}

//_____________________________________________________________________
void Kinematics::FixVariable(int varNumber)
{
  // Unset the range of variable number 'varNumber'. Set it to its current value.

  // First we do some checks
  if( varNumber<1 || varNumber>fNVars )
    cerr << "ERROR in Kinematics::FixVariable(int):\n"
	 << "Index out-of-bounds!\n";

  else if( fVar.size()==0 ) 
    cerr << "ERROR in Kinematics::FixVariable(int)\n"
	 << "Independent kinematic variables have not been initialized!\n";

  else if( fIsVar[varNumber-1] ) {
    fIsVar[varNumber-1] = false;
    
    // Reset all variables
    fLowerLimit[varNumber-1] = *fVar[varNumber-1];
    fUpperLimit[varNumber-1] = *fVar[varNumber-1];
    fStepSize[varNumber-1] = 0.0;
    fNumberOfSteps[varNumber-1] = 1;
    
    // Go to first step
    fStepVar[varNumber-1] = 0;
    
    // Number of physical points may change
    fNrOfPhysicals = -1;
  }
}

//_____________________________________________________________________
void Kinematics::FixVariables()
{
  // Calls FixVariable(int) on all variables
  for(int var=1; var<=fNVars; ++var)
    FixVariable(var);
}

//_____________________________________________________________________
void Kinematics::GoTo(int totalStep)
{
  //  Proceed to the 'totalStep'th point in the grid of independent variables.

  // Total number of steps
  int totNrOfSteps = GetNumberOfSteps();

  // First we do some checks
  if( totalStep<0 || totalStep>=totNrOfSteps )
    cerr << "ERROR in Kinematics::GoTo(int):\n"
	 << "Invalid step. Should be in range [0,"
	 << totNrOfSteps-1 << "].\n";

  else if( fVar.size()==0 ) 
    cerr << "ERROR in Kinematics::GoTo(int)\n"
	 << "Independent kinematic variables have not been initialized!\n";

  else {  
    int prodN;
    for(int i = fNVars - 1; i >= 0; i--)
      {
	prodN = GetNumberOfSteps()/fNumberOfSteps[fNVars - 1];
	fStepVar[i] = totalStep;
	for(int j = fNVars - 1; j > i; j--)
	  {
	    fStepVar[i] -= fStepVar[j]*prodN;
	    prodN = prodN/fNumberOfSteps[j - 1];
	  }
	fStepVar[i] = fStepVar[i]/prodN;
      }

    // Set variables
    for(int i=0; i<fNVars; ++i)
      *fVar[i] = fLowerLimit[i] + fStepVar[i] * fStepSize[i];

    UpdateKinematics();
  }
}

//_____________________________________________________________________
void Kinematics::GoTo(int* steps)
{
  // Proceed to point in the grid of independent variables specified by the
  // arguments. The i'th argument fixes the position in the grid of the 'i'th variable.
  //
  // CAUTION: It is assumed that the size of the steps array equals fNVars.


  bool updateSteps = true;
  int i = 0;
  
  if( fVar.size()==0 )
    {
      cerr << "ERROR in Kinematics::GoTo(int[]):\n"
	   << "Independent kinematic variables have not been initialized!\n";
      updateSteps = false;
    }
 
  while(updateSteps && i < fNVars)
    {
      if(steps[i] < 0 || steps[i] >= fNumberOfSteps[i])
	{
	  cerr << "ERROR in Kinematics::GoTo(int[]):\n"
	       << "Invalid \"" << GetVarName(i + 1) << "\" step. "
	       << "Should be in range [0," << fNumberOfSteps[i] - 1 << "].\n";
	  updateSteps = false;
	}
      i++;
    }

  if(updateSteps)
    {
      for(int i = 0; i < fNVars; i++) {
	fStepVar[i] = steps[i];
	*fVar[i] = fLowerLimit[i] + fStepVar[i] * fStepSize[i];
      }
      UpdateKinematics();
    }
}

//_____________________________________________________________________
void Kinematics::GoTo(int stepVar1, int stepVar2)
{
  // Proceed to point in the grid of independent variables specified by the
  // arguments. The i'th argument fixes the position in the grid of the 'i'th variable.
  if( fNVars != 2 ) {
    cerr << "ERROR in Kinematics::GoTo(int,int): "
	 << "Method only valid in case of 2 independent variables." << endl;
    assert( fNVars == 2 );
  }

  int list[] = {stepVar1,stepVar2};
  GoTo( list );
}

//_____________________________________________________________________
void Kinematics::GoTo(int stepVar1, int stepVar2, int stepVar3)
{
  // Proceed to point in the grid of independent variables specified by the
  // arguments. The i'th argument fixes the position in the grid of the 'i'th variable.
  if( fNVars != 3 ) {
    cerr << "ERROR in Kinematics::GoTo(int,int,int): "
	 << "Method only valid in case of 3 independent variables." << endl;
    assert( fNVars == 3 );
  }

  int list[] = {stepVar1,stepVar2,stepVar3};
  GoTo( list );
}

//_____________________________________________________________________
void Kinematics::GoTo(int stepVar1, int stepVar2, int stepVar3, int stepVar4)
{
  // Proceed to point in the grid of independent variables specified by the
  // arguments. The i'th argument fixes the position in the grid of the 'i'th variable.
  if( fNVars != 4 ) {
    cerr << "ERROR in Kinematics::GoTo(int,int,int,int): "
	 << "Method only valid in case of 4 independent variables." << endl;
    assert( fNVars == 4 );
  }

  int list[] = {stepVar1,stepVar2,stepVar3,stepVar4};
  GoTo( list );
}

//_____________________________________________________________________
bool Kinematics::IsFixed() const
{
  // Check whether any of the independent variables has been given a range.
  for(int i = 0; i < fNVars; i++)
    if(fIsVar[i])
      return false;

  return true;
}

//_____________________________________________________________________
bool Kinematics::IsFixed(int varNumber) const
{
  //  Check whether the 'varNumber'th variable has been given a range.

  // First we do some checks
  if( varNumber<1 || varNumber>fNVars ) {
    cerr << "ERROR in Kinematics::IsFixed(int):\n"
	 << "Index out-of-bounds!\n";
    return true;
  }

  return !fIsVar[varNumber-1];
}

//_____________________________________________________________________
int Kinematics::Next()
{
  // Proceed to the next step in the grid of independent variables.
  // Return value is zero when the end of the grid is reached.

  int step = GetStep();

  // Check whether we are at the end of the grid.
  if( step == (GetNumberOfSteps()-1) ) return 0;

  GoTo(++step);
  return 1;
}

//_____________________________________________________________________
int Kinematics::GetNumberOfSteps() const
{
  // Number of points in the grid of independent variables
  int NSteps = 1;

  for(int i = 0; i < fNVars; i++)
    NSteps *= fNumberOfSteps[i];

  return NSteps;
}

//_____________________________________________________________________
int Kinematics::GetNumberOfPhysicalSteps() const
{
  // Number of physical points in the grid of independent variables
  if( fNrOfPhysicals==-1 ) {
  
    Kinematics tk(*this); // temporary copy
    fNrOfPhysicals = 0;    // final result
    
    for(int step=0; step<tk.GetNumberOfSteps(); ++step) {
      tk.GoTo(step);
      if(tk.IsPhysical()) ++fNrOfPhysicals;
    }
  }

  return fNrOfPhysicals;
}    

//_____________________________________________________________________
int Kinematics::GetNumberOfSteps(int varNumber) const
{
  // Number of points in the grid over the 'varNumber'th independent
  // variable as specified in the format string.

  // First we do some checks
  if( varNumber<1 || varNumber>fNVars ) {
    cerr << "ERROR in Kinematics::GetNumberOfSteps(int):\n"
	 << "Index out-of-bounds!\n";
    return 0;
  }

  return fNumberOfSteps[varNumber-1];
}

//_____________________________________________________________________
double Kinematics::GetStepSize(int varNumber) const
{
  // Returns the size of the steps in between points in the grid of
  // the 'varNumber'th independent variable as specified in the format string.

  // First we do some checks
  if( varNumber<1 || varNumber>fNVars ) {
    cerr << "ERROR in Kinematics::GetStepSize(int):\n"
	 << "Index out-of-bounds!\n";
    return 0;
  }

  return fStepSize[varNumber-1];
}

//_____________________________________________________________________
int Kinematics::GetStep(int varNumber) const
{
  // Return the current position in the grid of the 'varNumber'th 
  // independent variable as specified in the format string.

  if( varNumber<1 || varNumber>fNVars)
    cerr << "ERROR in Kinematics::GetStep(int):\n"
	 << "Index out-of-bounds!\n";
  else 
    return fStepVar[varNumber-1];
  
  return -1;
}

//_____________________________________________________________________
int Kinematics::GetStep() const
{
  // Return the current position in the grid of the 'varNumber'th 
  // independent variable as specified in the format string.

  int 
    step = 0,
    prodN = 1;

  for(int i = 0; i < fNVars; i++)
    {
      step += fStepVar[i]*prodN;
      prodN *= fNumberOfSteps[i];
    }

  return step;
}


//_____________________________________________________________________
double Kinematics::EnergyConservation(double pk)
{
  // Returns the deviation from conservation of energy in the CM for the
  // given kaon momentum with the photon's energy and momentum fixed.

  // See (74) on p.18 of Stijn's notes.
  return sqrt(fMk*fMk+pk*pk) + sqrt(fMy*fMy+pk*pk)
    - sqrt(fMp*fMp+fKcm*fKcm) - fWcm;
}


}  // namespace nucqcd
