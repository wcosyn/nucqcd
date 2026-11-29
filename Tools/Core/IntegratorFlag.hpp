/*! \file IntegratorFlag.hpp
 * \brief The `integrator` option of the Glauber and Knockout classes: IntegrationMethod and its conversion from an integer or a name
 */
#ifndef INTEGRATORFLAG_HPP
#define INTEGRATORFLAG_HPP

#include <Integrator/numint/integration_method.hpp>
#include <Tools/Core/ErrorMessage.hpp>

#include <cctype>
#include <stdexcept>
#include <string>

namespace nucqcd {

using numint::IntegrationMethod;

/*! The integrator of the Glauber and Knockout classes: 1 (numint::cube_romb) or 2 (numint::cube_adaptive, what the
 * tests and the published results use), or a Cuba method: 3 Cuhre, 4 Vegas, 5 Suave, 6 Divonne (see numint::IntegrationMethod). 0, the old `rombergerN` (the "Wim's romberg fubini"), was removed in 2026-11:
 * in the Glauber grids its calls were already commented out, so it silently gave grids without FSI.
 * \param flag the integer that the command lines of the programs give
 * \return the method
 * \throw std::invalid_argument for any other value
 */
inline IntegrationMethod integration_method(int flag) {
  if (flag < 1 || flag > 6)
    throw std::invalid_argument(nucqcd::ErrorMessage() << "integrator must be 1 (numint::cube_romb), 2 (numint::cube_adaptive) or 3-6 (Cuhre, Vegas, Suave, Divonne), got "
                                                       << flag << " (0, the old rombergerN, was removed)");
  return static_cast<IntegrationMethod>(flag);
}

/*! As integration_method(int), for a name or a number given as a string
 * \param name "romberg", "adaptive", "cuhre", "vegas", "suave", "divonne" (any case), or "1" to "6"
 * \throw std::invalid_argument for any other string
 */
inline IntegrationMethod integration_method(const std::string &name) {
  std::string lower;
  for (char c : name) lower += static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
  if (lower == "romberg" || lower == "1") return IntegrationMethod::Romberg;
  if (lower == "adaptive" || lower == "2") return IntegrationMethod::Adaptive;
  if (lower == "cuhre" || lower == "3") return IntegrationMethod::Cuhre;
  if (lower == "vegas" || lower == "4") return IntegrationMethod::Vegas;
  if (lower == "suave" || lower == "5") return IntegrationMethod::Suave;
  if (lower == "divonne" || lower == "6") return IntegrationMethod::Divonne;
  throw std::invalid_argument(nucqcd::ErrorMessage() << "integration method must be \"romberg\" (1), \"adaptive\" (2), \"cuhre\" (3), \"vegas\" (4), \"suave\" (5) or \"divonne\" (6), got \"" << name << "\"");
}

}  // namespace nucqcd

#endif
