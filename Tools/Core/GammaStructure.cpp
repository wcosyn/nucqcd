/*
 * GammaStructure.hpp
 *
 * This class represents a general complex 4x4 matrix
 * The matrix is decomposed in a complete set of gamma matrices:
 * - unity (U)
 * - gamma_5 (G5)
 * - gamma_mu (Gmu)
 * - gamma_5 gamma_mu (G5Gmu)
 * - gamma_0 gamma_i (Ai)
 * - gamma_5 gamma_0 gamma_i (Si)
 * We choose our gamma matrices in the chiral representation
 *
 * author: Pieter Vancraeyveld (pieter.vancraeyveld@ugent.be)
 *
 */

#include <Tools/Core/GammaStructure.hpp>
#include <Tools/Core/constants.hpp>
#include <iostream>
using std::cout; using std::cerr; using std::endl;
using std::ostream;
#include <complex>

namespace nucqcd {

using std::complex;

//-------------------------------------------------------------------------
//-------------------------------------------------------------------------

/* Multiplication tables multTable[][] and multTableCoeff[][]:
 * hold information about multiplication of two gamma matrices.
 * The product of (gamma matrix i) times (gamma matrix j)
 * is (multTableCoeff[i][j] * gamma matrix multTable[i][j])
 */

const int GammaStructure::multTable[16][16] =
  { {  0,  1,  2,  3,  4,  5,  6,  7,  8,  9, 10, 11, 12, 13, 14, 15 },
    {  1,  0, 10, 11, 12,  6,  5, 13, 14, 15,  2,  3,  4,  7,  8,  9 },
    {  2, 10,  0, 15, 14,  7, 13,  5, 12, 11,  1,  9,  8,  6,  4,  3 },
    {  3, 11, 15,  0, 13,  8, 14, 12,  5, 10,  9,  1,  7,  4,  6,  2 },
    {  4, 12, 14, 13,  0,  9, 15, 11, 10,  5,  8,  7,  1,  3,  2,  6 },
    {  5,  6,  7,  8,  9,  0,  1,  2,  3,  4, 13, 14, 15, 10, 11, 12 },
    {  6,  5, 13, 14, 15,  1,  0, 10, 11, 12,  7,  8,  9,  2,  3,  4 },
    {  7, 13,  5, 12, 11,  2, 10,  0, 15, 14,  6,  4,  3,  1,  9,  8 },
    {  8, 14, 12,  5, 10,  3, 11, 15,  0, 13,  4,  6,  2,  9,  1,  7 },
    {  9, 15, 11, 10,  5,  4, 12, 14, 13,  0,  3,  2,  6,  8,  7,  1 },
    { 10,  2,  1,  9,  8, 13,  7,  6,  4,  3,  0, 15, 14,  5, 12, 11 },
    { 11,  3,  9,  1,  7, 14,  8,  4,  6,  2, 15,  0, 13, 12,  5, 10 },
    { 12,  4,  8,  7,  1, 15,  9,  3,  2,  6, 14, 13,  0, 11, 10,  5 },
    { 13,  7,  6,  4,  3, 10,  2,  1,  9,  8,  5, 12, 11,  0, 15, 14 },
    { 14,  8,  4,  6,  2, 11,  3,  9,  1,  7, 12,  5, 10, 15,  0, 13 },
    { 15,  9,  3,  2,  6, 12,  4,  8,  7,  1, 11, 10,  5, 14, 13,  0 } };

const complex<double> GammaStructure::multTableCoeff[16][16] =
  { { complex<double>(1.0,0.0), complex<double>(1.0,0.0),
      complex<double>(1.0,0.0), complex<double>(1.0,0.0),
      complex<double>(1.0,0.0), complex<double>(1.0,0.0),
      complex<double>(1.0,0.0), complex<double>(1.0,0.0),
      complex<double>(1.0,0.0), complex<double>(1.0,0.0),
      complex<double>(1.0,0.0), complex<double>(1.0,0.0),
      complex<double>(1.0,0.0), complex<double>(1.0,0.0),
      complex<double>(1.0,0.0), complex<double>(1.0,0.0) },

    { complex<double>( 1.0,0.0), complex<double>( 1.0,0.0),
      complex<double>( 1.0,0.0), complex<double>( 1.0,0.0),
      complex<double>( 1.0,0.0), complex<double>(-1.0,0.0),
      complex<double>(-1.0,0.0), complex<double>(-1.0,0.0),
      complex<double>(-1.0,0.0), complex<double>(-1.0,0.0),
      complex<double>( 1.0,0.0), complex<double>( 1.0,0.0),
      complex<double>( 1.0,0.0), complex<double>(-1.0,0.0),
      complex<double>(-1.0,0.0), complex<double>(-1.0,0.0) },
      
    { complex<double>( 1.0,0.0), complex<double>(-1.0, 0.0),
      complex<double>(-1.0,0.0), complex<double>( 0.0,-1.0),
      complex<double>( 0.0,1.0), complex<double>(-1.0, 0.0),
      complex<double>( 1.0,0.0), complex<double>( 1.0, 0.0),
      complex<double>( 0.0,1.0), complex<double>( 0.0,-1.0),
     complex<double>( 1.0,0.0), complex<double>( 0.0,-1.0),
      complex<double>( 0.0,1.0), complex<double>(-1.0, 0.0),
      complex<double>( 0.0,1.0), complex<double>( 0.0,-1.0) },

    { complex<double>( 1.0, 0.0), complex<double>(-1.0, 0.0),
      complex<double>( 0.0, 1.0), complex<double>(-1.0, 0.0),
      complex<double>( 0.0,-1.0), complex<double>(-1.0, 0.0),
      complex<double>( 1.0, 0.0), complex<double>( 0.0,-1.0),
      complex<double>( 1.0, 0.0), complex<double>( 0.0, 1.0),
      complex<double>( 0.0, 1.0), complex<double>( 1.0, 0.0),
      complex<double>( 0.0,-1.0), complex<double>( 0.0,-1.0),
      complex<double>(-1.0, 0.0), complex<double>( 0.0, 1.0) },

    { complex<double>( 1.0, 0.0), complex<double>(-1.0,0.0),
      complex<double>( 0.0,-1.0), complex<double>( 0.0,1.0),
      complex<double>(-1.0, 0.0), complex<double>(-1.0,0.0),
      complex<double>( 1.0, 0.0), complex<double>( 0.0,1.0),
      complex<double>( 0.0,-1.0), complex<double>( 1.0,0.0),
      complex<double>( 0.0,-1.0), complex<double>( 0.0,1.0),
      complex<double>( 1.0, 0.0), complex<double>( 0.0,1.0),
      complex<double>( 0.0,-1.0), complex<double>(-1.0,0.0) },

    { complex<double>(1.0,0.0), complex<double>(1.0,0.0),
      complex<double>(1.0,0.0), complex<double>(1.0,0.0),
      complex<double>(1.0,0.0), complex<double>(1.0,0.0),
      complex<double>(1.0,0.0), complex<double>(1.0,0.0),
      complex<double>(1.0,0.0), complex<double>(1.0,0.0),
      complex<double>(1.0,0.0), complex<double>(1.0,0.0),
      complex<double>(1.0,0.0), complex<double>(1.0,0.0),
      complex<double>(1.0,0.0), complex<double>(1.0,0.0) },

    { complex<double>( 1.0,0.0), complex<double>( 1.0,0.0),
      complex<double>( 1.0,0.0), complex<double>( 1.0,0.0),
      complex<double>( 1.0,0.0), complex<double>(-1.0,0.0),
      complex<double>(-1.0,0.0), complex<double>(-1.0,0.0),
      complex<double>(-1.0,0.0), complex<double>(-1.0,0.0),
      complex<double>( 1.0,0.0), complex<double>( 1.0,0.0),
      complex<double>( 1.0,0.0), complex<double>(-1.0,0.0),
      complex<double>(-1.0,0.0), complex<double>(-1.0,0.0) },

    { complex<double>( 1.0,0.0), complex<double>(-1.0, 0.0),
      complex<double>(-1.0,0.0), complex<double>( 0.0,-1.0),
      complex<double>( 0.0,1.0), complex<double>(-1.0, 0.0),
      complex<double>( 1.0,0.0), complex<double>( 1.0, 0.0),// 7
      complex<double>( 0.0,1.0), complex<double>( 0.0,-1.0),
      complex<double>( 1.0,0.0), complex<double>( 0.0,-1.0),
      complex<double>( 0.0,1.0), complex<double>(-1.0, 0.0),
      complex<double>( 0.0,1.0), complex<double>( 0.0,-1.0) },

    { complex<double>( 1.0, 0.0), complex<double>(-1.0, 0.0),
      complex<double>( 0.0, 1.0), complex<double>(-1.0, 0.0),
      complex<double>( 0.0,-1.0), complex<double>(-1.0, 0.0),
      complex<double>( 1.0, 0.0), complex<double>( 0.0,-1.0),
      complex<double>( 1.0, 0.0), complex<double>( 0.0, 1.0),
      complex<double>( 0.0, 1.0), complex<double>( 1.0, 0.0),
      complex<double>( 0.0,-1.0), complex<double>( 0.0,-1.0),
      complex<double>(-1.0, 0.0), complex<double>( 0.0, 1.0) },

    { complex<double>( 1.0, 0.0), complex<double>(-1.0,0.0),
      complex<double>( 0.0,-1.0), complex<double>( 0.0,1.0),
      complex<double>(-1.0, 0.0), complex<double>(-1.0,0.0),
      complex<double>( 1.0, 0.0), complex<double>( 0.0,1.0),
      complex<double>( 0.0,-1.0), complex<double>( 1.0,0.0),
      complex<double>( 0.0,-1.0), complex<double>( 0.0,1.0),
      complex<double>( 1.0, 0.0), complex<double>( 0.0,1.0),
      complex<double>( 0.0,-1.0), complex<double>(-1.0,0.0) },

    { complex<double>( 1.0, 0.0), complex<double>(-1.0, 0.0),
      complex<double>(-1.0, 0.0), complex<double>( 0.0, 1.0),
      complex<double>( 0.0,-1.0), complex<double>( 1.0, 0.0),
      complex<double>(-1.0, 0.0), complex<double>(-1.0, 0.0),
      complex<double>( 0.0, 1.0), complex<double>( 0.0,-1.0),
      complex<double>( 1.0, 0.0), complex<double>( 0.0, 1.0),
      complex<double>( 0.0,-1.0), complex<double>( 1.0, 0.0),
      complex<double>( 0.0, 1.0), complex<double>( 0.0,-1.0) },

    { complex<double>( 1.0, 0.0), complex<double>(-1.0, 0.0),
      complex<double>( 0.0,-1.0), complex<double>(-1.0, 0.0),
      complex<double>( 0.0, 1.0), complex<double>( 1.0, 0.0),
      complex<double>(-1.0, 0.0), complex<double>( 0.0,-1.0), // 11
      complex<double>(-1.0, 0.0), complex<double>( 0.0, 1.0),
      complex<double>( 0.0,-1.0), complex<double>( 1.0, 0.0),
      complex<double>( 0.0, 1.0), complex<double>( 0.0,-1.0),
      complex<double>( 1.0, 0.0), complex<double>( 0.0, 1.0) },

    { complex<double>( 1.0, 0.0), complex<double>(-1.0, 0.0),
      complex<double>( 0.0, 1.0), complex<double>( 0.0,-1.0),
      complex<double>(-1.0, 0.0), complex<double>( 1.0, 0.0),
      complex<double>(-1.0, 0.0), complex<double>( 0.0, 1.0),
      complex<double>( 0.0,-1.0), complex<double>(-1.0, 0.0),
      complex<double>( 0.0, 1.0), complex<double>( 0.0,-1.0),
      complex<double>( 1.0, 0.0), complex<double>( 0.0, 1.0),
      complex<double>( 0.0,-1.0), complex<double>( 1.0, 0.0) },

    { complex<double>( 1.0, 0.0), complex<double>(-1.0, 0.0),
      complex<double>(-1.0, 0.0), complex<double>( 0.0, 1.0),
      complex<double>( 0.0,-1.0), complex<double>( 1.0, 0.0),
      complex<double>(-1.0, 0.0), complex<double>(-1.0, 0.0),
      complex<double>( 0.0, 1.0), complex<double>( 0.0,-1.0),
      complex<double>( 1.0, 0.0), complex<double>( 0.0, 1.0),
      complex<double>( 0.0,-1.0), complex<double>( 1.0, 0.0),
      complex<double>( 0.0, 1.0), complex<double>( 0.0,-1.0) },

    { complex<double>( 1.0, 0.0), complex<double>(-1.0, 0.0),
      complex<double>( 0.0,-1.0), complex<double>(-1.0, 0.0),
      complex<double>( 0.0, 1.0), complex<double>( 1.0, 0.0),
      complex<double>(-1.0, 0.0), complex<double>( 0.0,-1.0),
      complex<double>(-1.0, 0.0), complex<double>( 0.0, 1.0),
      complex<double>( 0.0,-1.0), complex<double>( 1.0, 0.0),
      complex<double>( 0.0, 1.0), complex<double>( 0.0,-1.0),
      complex<double>( 1.0, 0.0), complex<double>( 0.0, 1.0) },

    { complex<double>( 1.0, 0.0), complex<double>(-1.0, 0.0),
      complex<double>( 0.0, 1.0), complex<double>( 0.0,-1.0),
      complex<double>(-1.0, 0.0), complex<double>( 1.0, 0.0),
      complex<double>(-1.0, 0.0), complex<double>( 0.0, 1.0),
      complex<double>( 0.0,-1.0), complex<double>(-1.0, 0.0),
      complex<double>( 0.0, 1.0), complex<double>( 0.0,-1.0),
      complex<double>( 1.0, 0.0), complex<double>( 0.0, 1.0),
      complex<double>( 0.0,-1.0), complex<double>( 1.0, 0.0) } };



//-------------------------------------------------------------------------

// Constructors
// ------------

/* The most general constructor
 * which specifies all coefficients.
 * Standard values are zero from component 7 onwards
 */
GammaStructure::GammaStructure(const std::complex<double>& c1,
			       const std::complex<double>& c2,
			       const std::complex<double>& c3, 
			       const std::complex<double>& c4,
			       const std::complex<double>& c5, 
			       const std::complex<double>& c6,
			       const std::complex<double>& c7, 
			       const std::complex<double>& c8,
			       const std::complex<double>& c9, 
			       const std::complex<double>& c10,
			       const std::complex<double>& c11, 
			       const std::complex<double>& c12,
			       const std::complex<double>& c13, 
			       const std::complex<double>& c14,
			       const std::complex<double>& c15, 
			       const std::complex<double>& c16)
  : nrComp(16),
    comp(new int[16]),
    compCoeff(new complex<double>[16])
{
  // fill comp[]
  for(int i=0; i<nrComp; i++)
    comp[i] = i;
  
  // Store coefficients
  compCoeff[0] = c1;
  compCoeff[1] = c3;
  compCoeff[2] = c4;
  compCoeff[3] = c5;
  compCoeff[4] = c6;
  compCoeff[5] = c2;
  compCoeff[6] = c7;
  compCoeff[7] = c8;
  compCoeff[8] = c9;
  compCoeff[9] = c10;
  compCoeff[10] = c11;
  compCoeff[11] = c12;
  compCoeff[12] = c13;
  compCoeff[13] = c14;
  compCoeff[14] = c15;
  compCoeff[15] = c16;
  
  crop();
    
}

//-------------------------------------------------------------------------

// Single component and default constructor

GammaStructure::GammaStructure(const std::complex<double>& c1)
  : nrComp(1),
    comp(new int[1]),
    compCoeff(new complex<double>[1])
{
  // store coefficients
  comp[0] = 0;
  compCoeff[0] = c1;
}

//-------------------------------------------------------------------------

// 2 component constructor

GammaStructure::GammaStructure(const std::complex<double>& c1,
			       const std::complex<double>& c2) 
  : nrComp(2),
    comp(new int[2]),
    compCoeff(new complex<double>[2])
{
  // store coefficients
  comp[0] = 0;
  comp[1] = 5;
  compCoeff[0] = c1;
  compCoeff[1] = c2;
  
  crop();
}

//-------------------------------------------------------------------------

// constructor with maximum 6 components

GammaStructure::GammaStructure(const std::complex<double>& c1, 
			       const std::complex<double>& c2,
			       const std::complex<double>& c3, 
			       const std::complex<double>& c4,
			       const std::complex<double>& c5, 
			       const std::complex<double>& c6) 
  : nrComp(6),
    comp(new int[6]),
    compCoeff(new complex<double>[6])
{
  // store coefficients
  for(int i=0; i<6; ++i)
    comp[i] = i;
    
  compCoeff[0] = c1;
  compCoeff[1] = c3;
  compCoeff[2] = c4;
  compCoeff[3] = c5;
  compCoeff[4] = c6;
  compCoeff[5] = c2;
  
  crop();
}

//-------------------------------------------------------------------------

// Constructor when all member data are given as arguments
// This constructor is private. It is used in operator*()

GammaStructure::GammaStructure(int nrComp_init,
			       int* comp_init,
			       std::complex<double>* compCoeff_init)
  : nrComp( nrComp_init ),
    comp( comp_init ),
    compCoeff( compCoeff_init ) 
{
    // empty body
}

//-------------------------------------------------------------------------

// Copy constructor

GammaStructure::GammaStructure(const GammaStructure& toCopy) 
  : nrComp( toCopy.nrComp ),
    comp( new int[nrComp] ),
    compCoeff( new complex<double>[nrComp] )
{
  // copy contents of comp[] and compCoeff[]
  for(int i=0; i<nrComp; i++) {
    comp[i] = toCopy.comp[i];
    compCoeff[i] = toCopy.compCoeff[i];
  }
}

//-------------------------------------------------------------------------
//-------------------------------------------------------------------------

/* Crop function
 * -------------
 * it is useless to store components whose coefficients are zero.
 * We check for this and delete them when necessary */

void GammaStructure::crop() 
{
  /* Count the number of coefficients equal to zero (store in countZeros)
   * and store the position of the non-zero components in nonZeroComp_index[]
   */
  int countZeros = 0;
  int nonZeroComp_index[16];
  
  static complex<double> zero(0.0, 0.0);
  
  for(int i=0; i<nrComp; i++) {
    if(compCoeff[i]==zero)
      countZeros++;
    else
      nonZeroComp_index[i-countZeros] = i;
  }
  
  /* if all components are zero, the GammaStructure = zero.
   * This is stored by putting the coeff. of the unity matrix to zero. */
  if(nrComp==countZeros) {
    // Release memory
    delete[] comp;
    delete[] compCoeff;
    
    // reallocate
    comp = new int[1];
    compCoeff = new complex<double>[1];
    
    // store appropriate values
    comp[0] = 0;
    compCoeff[0] = 0.0;
    nrComp = 1;
  }
  
  /* If the GammaStructure is non-zero, but some coefficients
   * are.
   */
  else if(countZeros>0) {
    // allocate memory for a reduced comp[] and compCoeff[]
    int* new_comp = new int[nrComp-countZeros];
    complex<double>* new_compCoeff =
      new complex<double>[nrComp-countZeros];
    
    /* Store non-zero components in new_comp[] and new_compCoeff[]
     * the location of those non-zero components was stored
     * in nonZeroComp_index[] */
    for(int i=0; i<nrComp-countZeros; i++) {
      new_comp[i] = comp[ nonZeroComp_index[i] ];
      new_compCoeff[i] = compCoeff[ nonZeroComp_index[i] ];
    } // end loop over new components
    
    // release memory of old component arrays
    delete[] comp;
    delete[] compCoeff;
    
    // link comp[] and compCoeff[] to the reduced arrays
    comp = new_comp;
    compCoeff = new_compCoeff;
    
    // finaly reset the number of components
    nrComp -= countZeros;
  }
  
  // if countZeros==0, nothing needs to be done
}

//-------------------------------------------------------------------------
//-------------------------------------------------------------------------

// Destructor
// ----------
GammaStructure::~GammaStructure() {
  delete[] comp;
  delete[] compCoeff;
}

//-------------------------------------------------------------------------
//-------------------------------------------------------------------------

// Assignment
// ----------

GammaStructure& GammaStructure::operator=(const GammaStructure& toCopy) 
{
  if(this != &toCopy) // Avoid self-assignment
    {  
      // if the number of components differs, reallocate memory
      if(nrComp != toCopy.nrComp) {
	delete[] comp;
	delete[] compCoeff;
        
	nrComp = toCopy.nrComp;
	comp = new int[nrComp];
	compCoeff = new complex<double>[nrComp];
      }
      
      // copy contents of comp[] and compCoeff[]
      for(int i=0; i<nrComp; i++) {
	comp[i] = toCopy.comp[i];
	compCoeff[i] = toCopy.compCoeff[i];
      }
    }
  
  return *this;
}

//-------------------------------------------------------------------------
//-------------------------------------------------------------------------

// Addition
// --------

Matrix<4, 4> GammaStructure::value() const 
{
  /* 4x4 matrix that will hold the result
   * initialized to zero */
  Matrix<4, 4> result;
  
  // Evaluate all non-zero components
  for(int i=0; i<nrComp; i++)
    result.multiAdd(compCoeff[i], gammaBasis[ comp[i] ]);
  
  return result;
}

//-------------------------------------------------------------------------
//-------------------------------------------------------------------------

// Matrix operations
// -----------------

// Hermitian
GammaStructure GammaStructure::Hermitian() const
{
  GammaStructure result = *this;

  // The coefficients of G1,G2,G3 and G5G0 change sign after taking the hermitian.
  for(int i=0; i<nrComp; ++i) {
    if( comp[i]==2 || comp[i]==3 || comp[i]==4 || comp[i]==6 )
      result.compCoeff[i] = complex<double>( -result.compCoeff[i].real(),
					     result.compCoeff[i].imag());
    else
      result.compCoeff[i] = complex<double>( result.compCoeff[i].real(),
					     -result.compCoeff[i].imag());
  }

  return result;
}

//-------------------------------------------------------------------------

// Conjugate
GammaStructure GammaStructure::Conjugate() const
{
  GammaStructure result = *this;

  // The coefficients of G5,G0G1,G0G2 and G0G3 change sign after taking the conjugate
  for(int i=0; i<nrComp; ++i) {
    if( comp[i]==5 || comp[i]==10 || comp[i]==11 || comp[i]==12 )
      result.compCoeff[i] = complex<double>( -result.compCoeff[i].real(),
					     result.compCoeff[i].imag());
    else
      result.compCoeff[i] = complex<double>( result.compCoeff[i].real(),
					     -result.compCoeff[i].imag());
  }
  
  return result;
}

//-------------------------------------------------------------------------
//-------------------------------------------------------------------------

// Output
// ------

// Prints the structure in [..,..,..] format
void GammaStructure::print(void) const 
{
  cout << *this << endl;
}

//-------------------------------------------------------------------------

// Overwrite << operator for standard output
ostream& operator<<(ostream& output, const GammaStructure& gamma) 
{
  output << "[";
  
  int index = 0;
  
  for(int i=0; i<15; i++) {
    if(gamma.comp[index] == i) {
      if (abs(gamma.compCoeff[index]) >= nucqcd::strange_underflow)
	output << gamma.compCoeff[index];
      else
	output << complex<double>(0.0);
      if(index<(gamma.nrComp-1))
	index++;
    }
    else
      output << complex<double>(0.0);
    output << ",";
  }
  if(gamma.comp[index] == 15 && abs(gamma.compCoeff[index]) >=  nucqcd::strange_underflow)
    output << gamma.compCoeff[index];
  else
    output << complex<double>(0.0);
  
  output << "]";
  
  return output;
}

}  // namespace nucqcd



