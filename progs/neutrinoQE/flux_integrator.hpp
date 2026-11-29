/*! \file flux_integrator.hpp
 * \brief The integrator over the neutrino flux (energy of the scattered lepton, omega, cos theta) of the sdiff programs
 */
#ifndef NEUTRINOQE_FLUX_INTEGRATOR_HPP
#define NEUTRINOQE_FLUX_INTEGRATOR_HPP

#include <Integrator/numint/cube.hpp>

#include <stdexcept>
#include <string>

/*! The options of the integration over the flux for the carbon calculation of sdiff_Q2, sdiff_Q2p and sdiff_Q2QE, with the
 * precisions and Cuba parameters that these programs had in their calls of numint::vegas, cuhre, cube_romb, cube_adaptive
 * and divonne until 2026-11.
 * \param fluxintegrator 0: Vegas, 1: Cuhre, 2: Romberg, 3: adaptive cubature, 4: Divonne (the numbering of the command line)
 * \param statefile start of the name of the Cuba state files, "vegas", "cuhre" or "divonne" is appended
 * \return the options for numint::cube
 * \throw std::invalid_argument for another value of \p fluxintegrator
 */
inline numint::IntegrationOptions flux_integrator_options(int fluxintegrator, const std::string &statefile) {
  using numint::IntegrationMethod;
  numint::IntegrationOptions options{IntegrationMethod::Romberg, 1.E-25, 1.E-01, 100, 20000};  // epsabs, epsrel, minEval, maxEval of the Cuba methods
  options.cuba.flags = 2;
  options.cuba.seed = 235;
  switch (fluxintegrator) {
    case 0:  // Vegas with the default sampling parameters of Cuba (1000, 500, 1000, 0)
      options.method = IntegrationMethod::Vegas;
      options.cuba.statefile = statefile + "vegas";
      break;
    case 1:
      options.method = IntegrationMethod::Cuhre;
      options.cuba.key = 11;
      options.cuba.statefile = statefile + "cuhre";
      break;
    case 2:  // Romberg with epsrel 0.1
      break;
    case 3:
      options.method = IntegrationMethod::Adaptive;
      options.epsrel = 1.E-03;
      options.min_eval = 200;
      options.max_eval = 20000;
      break;
    case 4:
      options.method = IntegrationMethod::Divonne;
      options.cuba.key1 = 7;
      options.cuba.key2 = 7;
      options.cuba.key3 = 0;
      options.cuba.statefile = statefile + "divonne";
      break;
    default:
      throw std::invalid_argument("flux integrator must be 0 (Vegas), 1 (Cuhre), 2 (Romberg), 3 (adaptive) or 4 (Divonne)");
  }
  return options;
}

#endif
