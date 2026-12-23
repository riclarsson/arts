#include "surface_parameter.h"

#include <debug.h>

#include <algorithm>

namespace surface_scattering {

ModelParameter::ModelParameter(const String&               name,
                               const SurfacePoint&         surf_point,
                               const SurfaceSpectralField& surf_spectral_field,
                               const AscendingGrid&        f_grid,
                               const Numeric               lat,
                               const Numeric               lon) {
  const SurfacePropertyTag         grey{name};
  const SurfaceSpectralPropertyTag spectral{name};

  const bool in_field          = surf_point.contains(grey);
  const bool in_spectral_field = surf_spectral_field.contains(spectral);

  if (in_field == in_spectral_field)
    arts::user_error(
        R"(The parameter "{}" of a surface scattering model is {}.

It must be in one of the two: in surf_spectral_field if it depends on frequency, and otherwise in surf_field.

The properties at the position from surf_field: {:B,}
The properties of surf_spectral_field:         {:B,})",
        name,
        in_field ? "both in surf_field and in surf_spectral_field" : "neither in surf_field nor in surf_spectral_field",
        surf_point.keys(),
        surf_spectral_field.keys());

  if (in_spectral_field) {
    key    = spectral;
    values = surf_spectral_field[spectral].at(f_grid, lat, lon);
  } else {
    key    = SurfaceKeyVal{grey};
    values = Vector(f_grid.size(), surf_point[grey]);
  }
}

std::vector<ModelParameter> model_parameters(const std::vector<String>&  names,
                                             const SurfacePoint&         surf_point,
                                             const SurfaceSpectralField& surf_spectral_field,
                                             const AscendingGrid&        f_grid,
                                             const Numeric               lat,
                                             const Numeric               lon) {
  std::vector<ModelParameter> out;
  out.reserve(names.size());
  for (const String& name : names) out.emplace_back(name, surf_point, surf_spectral_field, f_grid, lat, lon);
  return out;
}

bool in_spectral_field(const std::vector<String>& names, const SurfaceSpectralField& surf_spectral_field) {
  return stdr::any_of(
      names, [&](const String& name) { return surf_spectral_field.contains(SurfaceSpectralPropertyTag{name}); });
}

Vector reflectivities(const ModelParameter& parameter) {
  constexpr Numeric rounding = 1e-9;

  Vector out = parameter.values;
  for (Numeric& r : out) {
    if (not(r >= -rounding and r <= 1.0 + rounding))
      arts::user_error("The reflectivity of a surface must be in [0, 1], but is {}.", r);
    r = std::clamp(r, 0.0, 1.0);
  }
  return out;
}

}  // namespace surface_scattering
