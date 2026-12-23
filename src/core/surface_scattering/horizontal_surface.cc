#include "horizontal_surface.h"

#include <arts_constants.h>
#include <arts_conversions.h>
#include <debug.h>

#include <algorithm>
#include <cmath>
#include <numeric>
#include <utility>

namespace surface_scattering {

namespace {
//! Zenith angles [deg] from their cosines
Vector zenith_angles(const ConstVectorView& mu) {
  if (const auto bad = stdr::find_if_not(mu, [](Numeric x) { return x > 0.0 and x <= 1.0; }); bad != mu.end())
    arts::user_error("The cosines of the directions to and from a surface must be in (0, 1], but one is {}.", *bad);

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
                                     const Numeric                      n_above_,
                                     const ConstVectorView&             mu_out)
    : models(models_),
      surf_spectral_field(surf_spectral_field_),
      surf_point(surf_field.at(lat_, lon_)),
      lat(lat_),
      lon(lon_),
      n_above(n_above_),
      za_out(zenith_angles(mu_out)) {
  surf_point.normal = {180.0, 0.0};  // Into the ground

  // The models have the same parts at all frequencies, so they tell which without any
  const Vector one_direction{0.0};
  const auto   properties = models.get_surface_scattering_model_properties(surf_point,
                                                                           surf_spectral_field,
                                                                           lat,
                                                                           lon,
                                                                           n_above,
                                                                           AscendingGrid{},
                                                                           one_direction,
                                                                           one_direction,
                                                                           za_out,
                                                                           one_direction);

  has_diffuse  = properties.brdf_matrix_diffuse.has_value();
  has_specular = properties.brdf_matrix_specular.has_value();
  depends      = models.dependence(surf_point, surf_spectral_field);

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

std::vector<Size> HorizontalSurface::first_alike(const ConstVectorView& mu0) const {
  std::vector<Size> out(mu0.size());
  std::iota(out.begin(), out.end(), Size{0});
  if (depends.frequency) return out;

  std::vector<Size> found;
  for (Size& i : out) {
    const auto first = stdr::find_if(
        found, [&](const Size j) { return mu0[i] == mu0[j] or (std::isnan(mu0[i]) and std::isnan(mu0[j])); });
    if (first == found.end())
      found.push_back(i);
    else
      i = *first;
  }
  return out;
}

HorizontalReflection HorizontalSurface::reflection(const Numeric          freq,
                                                   const ConstVectorView& mu_in,
                                                   const ConstVectorView& azimuth) const {
  // The models have the direction to look in for the incoming radiation, opposite to its propagation, and clockwise
  // azimuths.  The reflected radiation has azimuth 0.  The specular part is the same for all incoming directions.
  Vector za_in{0.0}, aa_in{0.0};
  if (has_diffuse) {
    za_in = zenith_angles(mu_in);
    aa_in.resize(azimuth.size());
    stdr::transform(azimuth, aa_in.begin(), [](Numeric x) { return std::fmod(Conversion::rad2deg(x) + 180.0, 360.0); });
  }

  const auto properties = models.get_surface_scattering_model_properties(
      surf_point, surf_spectral_field, lat, lon, n_above, AscendingGrid{freq}, za_in, aa_in, za_out, Vector{0.0});

  HorizontalReflection out;
  if (has_diffuse) {
    // The models' BRDF is that per steradian times pi
    out.diffuse.resize(za_out.size(), mu_in.size(), azimuth.size());
    for (Size i = 0; i < za_out.size(); i++)
      for (Size j = 0; j < mu_in.size(); j++)
        for (Size k = 0; k < azimuth.size(); k++)
          out.diffuse[i, j, k] = Constant::inv_pi * (*properties.brdf_matrix_diffuse)[0, j, k, i, 0];
  }
  if (has_specular) out.specular = (*properties.brdf_matrix_specular)[0, 0, 0, joker, 0];
  return out;
}

}  // namespace surface_scattering
