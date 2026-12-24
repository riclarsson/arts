#include "surface_parameter.h"

#include <debug.h>

#include <algorithm>

namespace surface_scattering {

void check_parameters(const std::vector<String>&  names,
                      const SurfacePoint&         surf_point,
                      const SurfaceSpectralField& surf_spectral_field) {
  std::vector<String> in_neither, in_both;
  for (const String& name : names) {
    const bool in_field          = surf_point.contains(SurfacePropertyTag{name});
    const bool in_spectral_field = surf_spectral_field.contains(SurfaceSpectralPropertyTag{name});
    if (in_field != in_spectral_field) continue;

    std::vector<String>& wrong = in_field ? in_both : in_neither;
    if (stdr::find(wrong, name) == wrong.end()) wrong.push_back(name);
  }

  if (in_neither.empty() and in_both.empty()) return;

  std::string wrong;
  if (not in_neither.empty()) wrong += arts::format("Missing in both fields: {:B,}\n", in_neither);
  if (not in_both.empty()) wrong += arts::format("Set in both fields:     {:B,}\n", in_both);

  arts::user_error(
      R"(Each parameter of a surface scattering model must be in one of the two surface fields.

It must be in surf_spectral_field if it depends on frequency, and otherwise in surf_field.

{}
surf_field has here:     {:B,}
surf_spectral_field has: {:B,})",
      wrong,
      surf_point.keys(),
      surf_spectral_field.keys());
}

std::vector<ModelParameter> model_parameters(const std::vector<String>&  names,
                                             const SurfacePoint&         surf_point,
                                             const SurfaceSpectralField& surf_spectral_field,
                                             const AscendingGrid&        f_grid,
                                             const Numeric               lat,
                                             const Numeric               lon) {
  check_parameters(names, surf_point, surf_spectral_field);

  std::vector<ModelParameter> out;
  out.reserve(names.size());
  for (const String& name : names) {
    const SurfacePropertyTag         grey{name};
    const SurfaceSpectralPropertyTag spectral{name};

    if (surf_spectral_field.contains(spectral))
      out.push_back({.key = spectral, .values = surf_spectral_field[spectral].at(f_grid, lat, lon)});
    else
      out.push_back({.key = SurfaceKeyVal{grey}, .values = Vector(f_grid.size(), surf_point[grey])});
  }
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
