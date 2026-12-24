#include "empirical.h"

#include <debug.h>

#include <algorithm>
#include <cmath>

#include "rtepack.h"
#include "specular.h"

namespace surface_scattering {

namespace {
//! The reflectance of a surface of the given emissivities
Muelmat complement(const Numeric ev, const Numeric eh) {
  return rtepack::power_reflectance(std::clamp(1.0 - ev, 0.0, 1.0), std::clamp(1.0 - eh, 0.0, 1.0));
}
}  // namespace

SpecularReflectance tessem_reflectance(const TessemNN&                      neth,
                                       const TessemNN&                      netv,
                                       const AscendingGrid&                 f_grid,
                                       const Numeric                        angle,
                                       const SurfacePoint&                  surf_point,
                                       const std::vector<SurfaceParameter>& derivatives) {
  if (std::isnan(surf_point.temperature) or not surf_point.contains(tessem_wind_speed) or
      not surf_point.contains(tessem_salinity))
    arts::user_error(
        R"(TESSEM requires the surface temperature [K], "wind speed" [m/s], and "salinity" [kg/kg] in surf_field.

The temperature:     {}
surf_field has here: {:B,})",
        surf_point.temperature,
        surf_point.keys());

  const auto at = [&](const SurfacePoint& point) {
    MuelmatVector R(f_grid.size());
    for (Size iv = 0; iv < f_grid.size(); iv++) {
      const Vector input{f_grid[iv], angle, point[tessem_wind_speed], point.temperature, point[tessem_salinity]};
      const Vector eh = tessem_emissivity(neth, input);
      const Vector ev = tessem_emissivity(netv, input);
      if (eh.empty() or ev.empty()) arts::user_error("TESSEM neural networks must have at least one output");
      R[iv] = complement(ev[0], eh[0]);
    }
    return R;
  };

  SpecularReflectance out{.values = at(surf_point), .derivatives = {}};
  out.derivatives.resize(derivatives.size());
  for (Size k = 0; k < derivatives.size(); k++) {
    const auto& [key, d]                = derivatives[k];
    const SurfaceKeyVal* const property = std::get_if<SurfaceKeyVal>(&key);
    if (property == nullptr or
        (*property != SurfaceKeyVal{SurfaceKey::t} and *property != SurfaceKeyVal{tessem_wind_speed} and
         *property != SurfaceKeyVal{tessem_salinity}))
      continue;

    SurfacePoint perturbed  = surf_point;
    perturbed[*property]   += d;

    MuelmatVector& dR = out.derivatives[k] = at(perturbed);
    for (Size iv = 0; iv < f_grid.size(); iv++) dR[iv] = (dR[iv] - out.values[iv]) / d;
  }
  return out;
}

Muelmat telsem_reflectance(const TelsemAtlas& atlas,
                           const Numeric      lat,
                           const Numeric      lon,
                           const Numeric      frequency,
                           const Numeric      angle,
                           const Numeric      max_distance) {
  const auto [ev, eh] = atlas.emissivity(lat, lon, angle, frequency, max_distance);
  return complement(ev, eh);
}

std::vector<String> TessemSurfaceScatterer::parameters() const {
  return {tessem_wind_speed.name, tessem_salinity.name};
}

SurfaceDependence TessemSurfaceScatterer::dependence(const SurfaceSpectralField& /*surf_spectral_field*/) const {
  return {.frequency = true, .azimuth = false};
}

SurfaceScatteringModelProperties TessemSurfaceScatterer::get_surface_scattering_model_properties(
    const SurfacePoint& surf_point,
    const SurfaceSpectralField& /*surf_spectral_field*/,
    Numeric /*lat*/,
    Numeric /*lon*/,
    Numeric /*n_above*/,
    const AscendingGrid&                 f_grid,
    const Vector&                        za_inc_grid,
    const Vector&                        aa_inc_grid,
    const Vector&                        za_scat_grid,
    const Vector&                        aa_scat_grid,
    const std::vector<SurfaceParameter>& derivatives) const {
  return specular_properties(
      [&](const Numeric angle) { return tessem_reflectance(neth, netv, f_grid, angle, surf_point, derivatives); },
      surf_point,
      za_inc_grid,
      aa_inc_grid,
      za_scat_grid,
      aa_scat_grid);
}

std::vector<String> TelsemSurfaceScatterer::parameters() const { return {}; }

SurfaceDependence TelsemSurfaceScatterer::dependence(const SurfaceSpectralField& /*surf_spectral_field*/) const {
  return {.frequency = true, .azimuth = false};
}

SurfaceScatteringModelProperties TelsemSurfaceScatterer::get_surface_scattering_model_properties(
    const SurfacePoint& surf_point,
    const SurfaceSpectralField& /*surf_spectral_field*/,
    Numeric lat,
    Numeric lon,
    Numeric /*n_above*/,
    const AscendingGrid& f_grid,
    const Vector&        za_inc_grid,
    const Vector&        aa_inc_grid,
    const Vector&        za_scat_grid,
    const Vector&        aa_scat_grid,
    const std::vector<SurfaceParameter>& /*derivatives*/) const {
  // The atlas depends on the position alone, so there are no derivatives
  const auto reflectance = [&](const Numeric angle) {
    SpecularReflectance R{.values = MuelmatVector(f_grid.size()), .derivatives = {}};
    for (Size iv = 0; iv < f_grid.size(); iv++) {
      R.values[iv] = telsem_reflectance(atlas, lat, lon, f_grid[iv], angle, max_distance);
    }
    return R;
  };

  return specular_properties(reflectance, surf_point, za_inc_grid, aa_inc_grid, za_scat_grid, aa_scat_grid);
}

}  // namespace surface_scattering
