#pragma once

#include <matpack.h>
#include <surf.h>
#include <surf_spectral_field.h>

#include <utility>
#include <variant>
#include <vector>

namespace surface_scattering {

/// A property of surf_field, or a property of surf_spectral_field
using SurfaceParameterKey = std::variant<SurfaceKeyVal, SurfaceSpectralPropertyTag>;

/// A surface property to differentiate by
struct SurfaceParameter {
  SurfaceParameterKey key;

  /// The perturbation for models without an analytical derivative
  Numeric d{};
};

/** A parameter of a surface model at a position
 *
 * A model knows its parameter by name.  It is the property of that name of
 * surf_spectral_field, or of surf_field if it does not depend on frequency.
 */
struct ModelParameter {
  /// The property that gives the parameter, which its derivative is by
  SurfaceParameterKey key;

  /// The parameter at each frequency
  Vector values;

  /** Throws if neither of the fields has the property, or if both do
   *
   *  @param name                Name of the property
   *  @param surf_point          The surface at the position, for the properties of surf_field
   *  @param surf_spectral_field The spectral surface field
   *  @param f_grid              Frequencies [Hz]
   *  @param lat                 Latitude [deg]
   *  @param lon                 Longitude [deg]
   */
  ModelParameter(const String&               name,
                 const SurfacePoint&         surf_point,
                 const SurfaceSpectralField& surf_spectral_field,
                 const AscendingGrid&        f_grid,
                 Numeric                     lat,
                 Numeric                     lon);
};

/// The parameters of the given names, see ModelParameter
[[nodiscard]] std::vector<ModelParameter> model_parameters(const std::vector<String>&  names,
                                                           const SurfacePoint&         surf_point,
                                                           const SurfaceSpectralField& surf_spectral_field,
                                                           const AscendingGrid&        f_grid,
                                                           Numeric                     lat,
                                                           Numeric                     lon);

/** Limits reflectivities to [0, 1]
 *
 *  @param r  Reflectivities
 *  @return   {the limited reflectivities, their derivatives by r: 1 within the limits and 0 outside}
 */
[[nodiscard]] std::pair<Vector, Vector> limited_reflectivity(const Vector& r);

}  // namespace surface_scattering
