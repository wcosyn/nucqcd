/*
 * GammaStructure_Operators.cpp
 * GammaStructure: the arithmetic operators
 * Part of the implementation of the class(es) of GammaStructure.cpp, split from it in 2026-11 (the functions were moved verbatim).
 */

#include <Tools/Core/GammaStructure.hpp>
#include <Tools/Core/constants.hpp>
#include <iostream>
using std::cout; using std::cerr; using std::endl;
using std::ostream;
#include <complex>
namespace nucqcd {
using std::complex;

GammaStructure GammaStructure::operator+(const GammaStructure& right) const
{
  /* If both GammaStructures have a single component, addition
   * is straight forward */
  if( nrComp * right.nrComp == 1 ) {
    if(comp[0]==right.comp[0]) {
      GammaStructure sum(1, new int[1], new complex<double>[1]);
      sum.comp[0] = comp[0];
      sum.compCoeff[0] = compCoeff[0] + right.compCoeff[0];
      
      return sum;
    }
    else {
      GammaStructure sum(2, new int[2], new complex<double>[2]);
      
      if(comp[0]>right.comp[0]) {
	sum.comp[0] = right.comp[0];
	sum.compCoeff[0] = right.compCoeff[0];
	sum.comp[1] = comp[0];
	sum.compCoeff[1] = compCoeff[0];
      }
      else {
	sum.comp[0] = comp[0];
	sum.compCoeff[0] = compCoeff[0];
	sum.comp[1] = right.comp[0];
	sum.compCoeff[1] = right.compCoeff[0];
      }
      
      return sum;
    }
  }
  
  else {
    /* initialize the GammaStructure that eventualy will hold the result.
     * It has 16 components that are all zero
     * It's done with the private constructor because the default constructor
     * would call crop() prematurely */
    GammaStructure sum(16, new int[16], new complex<double>[16]);
    
    static complex<double> zero(0.0);
    
    for(int i=0; i<sum.nrComp; i++) {
      sum.comp[i] = i;
      sum.compCoeff[i] = zero;
    }
    
    /* Store all non-zero components of the left side into sum
     * This only works because we know for sure that sum has all
     * 16 components */
    for(int i=0; i<nrComp; i++)
      sum.compCoeff[comp[i]] = compCoeff[i];
    
    /* Finally we add the coefficients of the right side to sum
     * Again this is only possible because sum has all 16 components */
    for(int i=0; i<right.nrComp; i++)
      sum.compCoeff[right.comp[i]] += right.compCoeff[i];
    
    // Remove all redundant components
    sum.crop();
    
    return sum;
  }
  
  // dummy return
  return GammaStructure(1.0);
}

//-------------------------------------------------------------------------

GammaStructure GammaStructure::operator-(const GammaStructure& right) const 
{
  /* If both GammaStructures have a single component, addition
   * is straight forward */
  if( nrComp * right.nrComp == 1 ) {
    if(comp[0]==right.comp[0]) {
      GammaStructure sum(1, new int[1], new complex<double>[1]);
      sum.comp[0] = comp[0];
      sum.compCoeff[0] = compCoeff[0] - right.compCoeff[0];
      
      return sum;
    }
    else {
      GammaStructure sum(2, new int[2], new complex<double>[2]);
      
      if(comp[0]>right.comp[0]) {
	sum.comp[0] = right.comp[0];
	sum.compCoeff[0] = -1.*right.compCoeff[0];
	sum.comp[1] = comp[0];
	sum.compCoeff[1] = compCoeff[0];
      }
      else {
	sum.comp[0] = comp[0];
	sum.compCoeff[0] = compCoeff[0];
	sum.comp[1] = right.comp[0];
	sum.compCoeff[1] = -1.*right.compCoeff[0];
      }
      
      return sum;
    }
  }
  
  else {
    /* initialize the GammaStructure that eventualy will hold the result.
     * It has 16 components that are all zero
     * It's done with the private constructor because the default constructor
     * would call crop() prematurely */
    GammaStructure sum(16, new int[16], new complex<double>[16]);
    
    static complex<double> zero(0.0);
    
    for(int i=0; i<sum.nrComp; i++) {
      sum.comp[i] = i;
      sum.compCoeff[i] = zero;
    }
    
    /* Store all non-zero components of the left side into sum
     * This only works because we know for sure that sum has all
     * 16 components */
    for(int i=0; i<nrComp; i++)
      sum.compCoeff[comp[i]] = compCoeff[i];
    
    /* Finally we add the coefficients of the right side to sum
     * Again this is only possible because sum has all 16 components */
    for(int i=0; i<right.nrComp; i++)
      sum.compCoeff[right.comp[i]] -= right.compCoeff[i];
    
    // Remove all redundant components
    sum.crop();
    
    return sum;
  }
  
  // dummy return
  return GammaStructure(1.0);
}

//-------------------------------------------------------------------------

GammaStructure& GammaStructure::operator+=(const GammaStructure& right)
{  
  /* If both GammaStructures have a single component, addition
   * is straight forward */
  if( nrComp * right.nrComp == 1 ) {
    if(comp[0]==right.comp[0]) {
      // Do the addition
      int *sumcomp = new int[1];
      complex<double> *sumcompCoeff = new complex<double>[1];
      sumcomp[0] = comp[0];
      sumcompCoeff[0] = compCoeff[0] + right.compCoeff[0];
      
      // Store the result in the left side
      nrComp = 1;
      delete[] comp;
      comp = sumcomp;
      delete[] compCoeff;
      compCoeff = sumcompCoeff;
    }
    else {
      int *sumcomp = new int[2];
      complex<double> *sumcompCoeff = new complex<double>[2];
      
      if(comp[0]>right.comp[0]) {
	sumcomp[0] = right.comp[0];
	sumcompCoeff[0] = right.compCoeff[0];
	sumcomp[1] = comp[0];
	sumcompCoeff[1] = compCoeff[0];
      }
      else {
	sumcomp[0] = comp[0];
	sumcompCoeff[0] = compCoeff[0];
	sumcomp[1] = right.comp[0];
	sumcompCoeff[1] = right.compCoeff[0];
      }

      // Store the result in the left side
      nrComp = 2;
      delete[] comp;
      comp = sumcomp;
      delete[] compCoeff;
      compCoeff = sumcompCoeff;
    }
  }
  
  else {
    /* initialize the GammaStructure that eventualy will hold the result.
     * It has 16 components that are all zero
     * It's done with the private constructor because the default constructor
     * would call crop() prematurely */
    int *sumcomp = new int[16];
    complex<double> *sumcompCoeff = new complex<double>[16];
    
    static complex<double> zero(0.0);
    
    for(int i=0; i<16; i++) {
      sumcomp[i] = i;
      sumcompCoeff[i] = zero;
    }
    
    /* Store all non-zero components of the left side into sum
     * This only works because we know for sure that sum has all
     * 16 components */
    for(int i=0; i<nrComp; i++)
      sumcompCoeff[comp[i]] = compCoeff[i];
    
    /* Finally we add the coefficients of the right side to sum
     * Again this is only possible because sum has all 16 components */
    for(int i=0; i<right.nrComp; i++)
      sumcompCoeff[right.comp[i]] += right.compCoeff[i];
    
    // Store the result in the left side
    nrComp = 16;
    delete[] comp;
    comp = sumcomp;
    delete[] compCoeff;
    compCoeff = sumcompCoeff;
  
    // Remove all redundant components
    crop();
  }
  
  return *this;
}

//-------------------------------------------------------------------------

GammaStructure& GammaStructure::operator-=(const GammaStructure& right)
{
  /* If both GammaStructures have a single component, addition
   * is straight forward */
  if( nrComp * right.nrComp == 1 ) {
    if(comp[0]==right.comp[0]) {
      // Do the addition
      int *sumcomp = new int[1];
      complex<double> *sumcompCoeff = new complex<double>[1];
      sumcomp[0] = comp[0];
      sumcompCoeff[0] = compCoeff[0] - right.compCoeff[0];
      
      // Store the result in the left side
      nrComp = 1;
      delete[] comp;
      comp = sumcomp;
      delete[] compCoeff;
      compCoeff = sumcompCoeff;
    }
    else {
      int *sumcomp = new int[2];
      complex<double> *sumcompCoeff = new complex<double>[2];
      
      if(comp[0]>right.comp[0]) {
	sumcomp[0] = right.comp[0];
	sumcompCoeff[0] = -1.*right.compCoeff[0];
	sumcomp[1] = comp[0];
	sumcompCoeff[1] = compCoeff[0];
      }
      else {
	sumcomp[0] = comp[0];
	sumcompCoeff[0] = compCoeff[0];
	sumcomp[1] = right.comp[0];
	sumcompCoeff[1] = -1.*right.compCoeff[0];
      }

      // Store the result in the left side
      nrComp = 2;
      delete[] comp;
      comp = sumcomp;
      delete[] compCoeff;
      compCoeff = sumcompCoeff;
    }
  }
  
  else {
    /* initialize the GammaStructure that eventualy will hold the result.
     * It has 16 components that are all zero
     * It's done with the private constructor because the default constructor
     * would call crop() prematurely */
    int *sumcomp = new int[16];
    complex<double> *sumcompCoeff = new complex<double>[16];
    
    static complex<double> zero(0.0);
    
    for(int i=0; i<16; i++) {
      sumcomp[i] = i;
      sumcompCoeff[i] = zero;
    }
    
    /* Store all non-zero components of the left side into sum
     * This only works because we know for sure that sum has all
     * 16 components */
    for(int i=0; i<nrComp; i++)
      sumcompCoeff[comp[i]] = compCoeff[i];
    
    /* Finally we add the coefficients of the right side to sum
     * Again this is only possible because sum has all 16 components */
    for(int i=0; i<right.nrComp; i++)
      sumcompCoeff[right.comp[i]] -= right.compCoeff[i];
    
    // Store the result in the left side
    nrComp = 16;
    delete[] comp;
    comp = sumcomp;
    delete[] compCoeff;
    compCoeff = sumcompCoeff;
  
    // Remove all redundant components
    crop();
  }
  
  return *this;
}

//-------------------------------------------------------------------------
//-------------------------------------------------------------------------

// Multiplication
// --------------

// (GammaStructure * double)

GammaStructure GammaStructure::operator*(double factor) const
{
  // make a copy of the GammaStructure;
  GammaStructure product = *this;
  
  product *= factor;
  
  return product;
}

//-------------------------------------------------------------------------

// (GammaStructure * complex)

GammaStructure GammaStructure::operator*(const std::complex<double>& factor) const
{
    // make a copy of the GammaStructure;
    GammaStructure product = *this;
    
    product *= factor;
    
    return product;
}

//-------------------------------------------------------------------------

// (GammaStructure * GammaStructure)

GammaStructure GammaStructure::operator*(const GammaStructure& right) const 
{
  /* If both GammaStructures have a single component, multiplication
   * is straight forward */
  if( nrComp * right.nrComp == 1 ) {
    GammaStructure product; // empty GammaStructure
    
    // product.nrComp is already =1
    product.comp[0] = multTable[comp[0]][right.comp[0]];
    product.compCoeff[0] = multTableCoeff[comp[0]][right.comp[0]]
      * compCoeff[0] * right.compCoeff[0];
    
    return product;
  }
  
  // if the product has multiple components
  else {
    /* initialize the GammaStructure that eventualy will hold the result.
     * It has 16 components that are all zero
     * It's done with the private constructor because the default constructor
     * would call crop() prematurely */
    GammaStructure product(16, new int[16], new complex<double>[16]);
    
    for(int i=0; i<product.nrComp; i++) {
      product.comp[i] = i;
      product.compCoeff[i] = 0.0;
    }
    
    /* We loop over all non-zero components of the left en right side.
     * The resulting component is stored in multTable[][].
     * The coefficient of this component is the product of the coefficients
     * of the left and right side multiplied by the value stored in
     * multTalbeCoeff[][]. */
    for(int i=0; i<nrComp; i++) {
      for(int j=0; j<right.nrComp; j++) {
	product.compCoeff[ multTable[comp[i]][right.comp[j]] ] +=
	  compCoeff[i] * right.compCoeff[j] *
	  multTableCoeff[comp[i]][right.comp[j]];
      }
    }
    
    // Finally, we remove all redundant components
    product.crop();
    
    // and return the result
    return product;
  }
  
  // dummy return
  return GammaStructure(1.0);
}

//-------------------------------------------------------------------------

// (double * GammaStructure)

GammaStructure operator*(double f, const GammaStructure& g) 
{
  return g*f; // this product is commutative
}

//-------------------------------------------------------------------------

// (complex * GammaStructure)

GammaStructure operator*(const complex<double>& f, const GammaStructure& g) 
{
  return g*f; // this product is commutative
}

//-------------------------------------------------------------------------

GammaStructure& GammaStructure::operator*=(double factor)
{
  // Multiply all non-zero components with the complex double
  for(int i=0; i<nrComp; i++)
    compCoeff[i] *= factor;
  
  return *this;
}

//-------------------------------------------------------------------------

GammaStructure& GammaStructure::operator*=(const std::complex<double>& factor)
{
  // Multiply all non-zero components with the complex double
  for(int i=0; i<nrComp; i++)
    compCoeff[i] *= factor;
  
  return *this;
}

//-------------------------------------------------------------------------

GammaStructure& GammaStructure::operator*=(const GammaStructure& right)
{
  /* If both GammaStructures have a single component, multiplication
   * is straight forward */
  if( nrComp * right.nrComp == 1 ) {

    // product.nrComp is already =1
    compCoeff[0] = multTableCoeff[comp[0]][right.comp[0]]
      * compCoeff[0] * right.compCoeff[0];
    comp[0] = multTable[comp[0]][right.comp[0]];

  }
  
  // if the product has multiple components
  else {
    /* initialize the GammaStructure comp and compCoeff arrays
     * that eventualy will hold the result.
     * It has 16 components that are all zero */
    int *productcomp = new int[16];
    complex<double> *productcompCoeff = new complex<double>[16];

    for(int i=0; i<16; i++) {
      productcomp[i] = i;
      productcompCoeff[i] = 0.0;
    }
    
    /* We loop over all non-zero components of the left en right side.
     * The resulting component is stored in multTable[][].
     * The coefficient of this component is the product of the coefficients
     * of the left and right side multiplied by the value stored in
     * multTalbeCoeff[][]. */
    for(int i=0; i<nrComp; i++) {
      for(int j=0; j<right.nrComp; j++) {
	productcompCoeff[ multTable[comp[i]][right.comp[j]] ] +=
	  compCoeff[i] * right.compCoeff[j] *
	  multTableCoeff[comp[i]][right.comp[j]];
      }
    }
    
    // Store the result in the left side
    nrComp = 16;
    delete[] comp;
    comp = productcomp;
    delete[] compCoeff;
    compCoeff = productcompCoeff;

    // Finally, we remove all redundant components
    crop();
  }
 
  return *this;
}

//-------------------------------------------------------------------------
//-------------------------------------------------------------------------

// Evaluate the structure and return the 4x4 matrix


}  // namespace nucqcd
