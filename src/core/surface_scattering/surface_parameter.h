#pragma once

#include <matpack.h>
#include <surf.h>
#include <surf_spectral_field.h>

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

/// What the reflection by a surface changes with, besides the angles to its normal
struct SurfaceDependence {
  bool frequency{};

  /// The azimuth between the rays
  bool azimuth{};
};

/// Whether a parameter of any of these names is in the spectral surface field, and thus depends on frequency
[[nodiscard]] bool in_spectral_field(const std::vector<String>& names, const SurfaceSpectralField& surf_spectral_field);

/** The values of a parameter that is a reflectivity
 *
 *  Throws if one is not in [0, 1], except for what the interpolation of the
 *  surface fields may add by rounding, which is removed.
 */
[[nodiscard]] Vector reflectivities(const ModelParameter& parameter);

}  // namespace surface_scattering
