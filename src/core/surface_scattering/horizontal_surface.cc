#include "horizontal_surface.h"

#include <arts_constants.h>
#include <arts_conversions.h>
#include <debug.h>

#include <algorithm>
#include <cmath>
#include <utility>

namespace surface_scattering {

namespace {
//! Zenith angles [deg] from their cosines
Vector zenith_angles(const ConstVectorView& mu) {
  Vector out(mu.size());
  stdr::transform(mu, out.begin(), [](Numeric x) { return Conversion::acosd(x); });
  return out;
}
}  // namespace

HorizontalSurface::HorizontalSurface(const MapOfSurfaceScatteringModel& models_,
                                     const SurfaceField&                surf_field,
                                     const SurfaceSpectralField&        surf_spectral_field_,
                                     const Numeric                      lat_,
                                     const Numeric                      lon_,
                                     const AscendingGrid&               freq_grid,
                                     const ConstVectorView&             mu_out)
    : models(models_),
      surf_spectral_field(surf_spectral_field_),
      surf_point(surf_field.at(lat_, lon_)),
      lat(lat_),
      lon(lon_),
      za_out(zenith_angles(mu_out)) {
  surf_point.normal = {180.0, 0.0};  // Into the ground

  // The specular part does not depend on the incoming direction, and one direction tells if there is a diffuse part
  const Vector one_direction{0.0};
  const auto   properties = models.get_surface_scattering_model_properties(
      surf_point, surf_spectral_field, lat, lon, freq_grid, one_direction, one_direction, za_out, one_direction);

  has_diffuse = properties.brdf_matrix_diffuse.has_value();
  mirror.resize(freq_grid.size(), properties.brdf_matrix_specular ? za_out.size() : 0);
  if (properties.brdf_matrix_specular) mirror = (*properties.brdf_matrix_specular)[joker, 0, 0, joker, 0];

  if (not has_diffuse and not specular())
    arts::user_error(
        R"(No surface scattering model has a weight at latitude {} and longitude {}.

There must be models, and with averaged models the surface mask of at least one must be positive here.

The models:                    {:B,}
The properties at the surface: {:B,}
)",
        lat,
        lon,
        models,
        surf_point.keys());
}

MuelmatTensor3 HorizontalSurface::brdf(const Numeric          freq,
                                       const ConstVectorView& mu_in,
                                       const ConstVectorView& azimuth) const {
  // The models have the direction to look in for the incoming radiation, opposite to its propagation, and clockwise
  // azimuths.  The reflected radiation has azimuth 0.
  Vector aa_in(azimuth.size());
  stdr::transform(azimuth, aa_in.begin(), [](Numeric x) { return std::fmod(Conversion::rad2deg(x) + 180.0, 360.0); });

  const auto properties = models.get_surface_scattering_model_properties(surf_point,
                                                                         surf_spectral_field,
                                                                         lat,
                                                                         lon,
                                                                         AscendingGrid{Vector{freq}},
                                                                         zenith_angles(mu_in),
                                                                         aa_in,
                                                                         za_out,
                                                                         Vector{0.0});

  // The models' BRDF is that per steradian times pi
  MuelmatTensor3 out(za_out.size(), mu_in.size(), azimuth.size());
  for (Size i = 0; i < za_out.size(); i++)
    for (Size j = 0; j < mu_in.size(); j++)
      for (Size k = 0; k < azimuth.size(); k++)
        out[i, j, k] = Constant::inv_pi * (*properties.brdf_matrix_diffuse)[0, j, k, i, 0];
  return out;
}

}  // namespace surface_scattering
