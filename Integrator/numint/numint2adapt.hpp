/**
 * @file numint2adapt.hpp 

 * @brief This file is a wrapper that uses the same style of function
 * calling but implements the adaptive cubuture rule which is obtained
 * fromt he code that is found on :
 * http://ab-initio.mit.edu/wiki/index.php/Cubature
 *
 * @author Klaas Vantournhout
 * @author Ghent University (2004-2009)
 * @author GSI Helmholtzzentrum für Schwerionenforschung GmbH (Darmstadt)
 * @author k.vantournhout@gsi.de
 */

#ifndef NUMINT_ADAPTIVE_CONVERSION
#define NUMINT_ADAPTIVE_CONVERSION 1

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif

#include <Integrator/numint/macros.hpp>
#include <Integrator/numint/typedef.hpp>
#include <Integrator/numint/numint_tools.hpp>

#include <cubature/cubature.h>

#include <Integrator/numint/adaptive_stats.hpp>


OPEN_NUMINT_NAMESPACE

template <typename T>
inline unsigned get_ada_size(const T &a) { return 0; }

template <>
inline unsigned get_ada_size(const double &a) { return 1; }

template <>
inline unsigned get_ada_size(const dcomplex &a) { return 2; }

template <>
inline unsigned get_ada_size(const vector_d &a) { return a.size(); }

template <>
inline unsigned get_ada_size(const vector_z &a) { return 2 * a.size(); }

template <typename T>
inline void ada2numint(unsigned fdim, double *res, T &a) {}

template<>
inline void ada2numint(unsigned fdim, double *res, double &a) { a = res[0]; }

template<>
inline void ada2numint(unsigned fdim, double *res, dcomplex &a) { a=dcomplex(res[0],res[1]); }

template<>
inline void ada2numint(unsigned fdim, double *res, vector_d &a) {
  for (unsigned i = 0; i < fdim; ++i) a[i] = res[i];
}

template<>
inline void ada2numint(unsigned fdim, double *res, vector_z &a) {
  for (unsigned i = 0; i < fdim/2; ++i) {
    a[i] = dcomplex(res[2*i],res[2*i+1]);
  }
}

template <typename T>
inline void numint2ada(unsigned fdim, double *res, T&a) {}

template <>
inline void numint2ada(unsigned fdim, double *res, double &a) {res[0] = a;}

template <>
inline void numint2ada(unsigned fdim, double *res, dcomplex &a) {res[0] = a.real(); res[1] = a.imag();}

template <>
inline void numint2ada(unsigned fdim, double *res, vector_d &a) {
  for (unsigned i = 0; i < fdim; ++i)
    res[i] = a[i];
}

template <>
inline void numint2ada(unsigned fdim, double *res, vector_z &a) {
  for (unsigned i = 0; i < fdim/2; ++i) {
    res[2*i  ] = a[i].real();
    res[2*i+1] = a[i].imag();
  }
}

/*! Adaptive cubature (hcubature of cubature 1.0.4 with a minimum number of evaluations), see numint::cube.
 * \param f the functor to integrate
 * \param a the lower limits
 * \param b the upper limits
 * \param epsabs the absolute precision
 * \param epsrel the relative precision
 * \param minEval minimum number of function evaluations
 * \param maxEval maximum number of function evaluations (0 = no limit)
 * \param result the integral value
 * \param neval value set to the number of function evaluations
 * \param dirty not used
 * \param compare not used
 * \param error if not null, hcubature's error estimate per component, in the type of the result (for a complex result the errors
 * of the real and imaginary parts)
 * \return the return code of hcubature
 */
template <typename T, unsigned N>
int cube_adaptive(const mdfunction<T,N> &f, const numint::array<double, N> &a,
                  const numint::array<double,N> &b, double epsabs, double epsrel, int minEval, int maxEval,
                  T &result, unsigned &neval, int dirty,
                  typename Convergence<T>::type compare=NULL, T *error=nullptr) {

  struct mdf2ada {

    static int exec(unsigned ndim, const double *x, void *fdata,
                  unsigned fdim, double *fval) {

      mdf2ada &p = * (mdf2ada *) fdata;

      numint::array<double,N> X;
      for (unsigned i = 0; i < N; ++i) X[i] = x[i];

      FN_EVAL<T,N>(p.f,X,p.ret);

      numint2ada(fdim,fval,p.ret);
      p.Ncall++;
      return 0;  // success (cubature stops when the integrand returns non-zero)
    }

    mdfunction<T,N> f;
    unsigned Ncall;
    T ret;
  };

  mdf2ada F;
  F.f = f;
  F.Ncall = 0;

  //double xmin[N], xmax[N];

  unsigned fdim;

  FN_EVAL<T,N>(f,a,result); F.Ncall++;
  fdim = get_ada_size(result);

  double val[fdim], err[fdim];

  // hcubature_minEval is hcubature of cubature 1.0.4 with the minimum number of evaluations of the 2010 adapt_integrate
  // (cmake/patches/cubature-1.0.4-nucqcd.patch); ERROR_INDIVIDUAL: every component has to reach the precision
  int code = hcubature_minEval(fdim, mdf2ada::exec, &F,
                               N,a.begin(),b.begin(),
                               static_cast<size_t>(minEval < 0 ? 0 : minEval),
                               static_cast<size_t>(maxEval < 0 ? 0 : maxEval),
                               epsabs,epsrel,ERROR_INDIVIDUAL,
                               val,err);


  adaptive_record(fdim, val, err, epsabs, epsrel, maxEval);

  ada2numint(fdim,val,result);
  if (error) {  // the error estimate of hcubature, per component (for a complex result those of the real and imaginary parts)
    *error = result;  // gives vectors their size
    ada2numint(fdim,err,*error);
  }

  neval = F.Ncall;

  return code;

}

CLOSE_NUMINT_NAMESPACE

#endif
