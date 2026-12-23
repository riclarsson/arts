#include "ross_li.h"

#include <arts_constants.h>
#include <arts_conversions.h>
#include <debug.h>

#include <algorithm>
#include <cmath>

#include "diffuse.h"

namespace surface_scattering {

namespace {
//! The kernels of the BRDF, and the derivative of the volumetric one by the hot-spot angle [1/deg]
struct RossLiKernels {
  Numeric volumetric, geometric, dvolumetric;

  RossLiKernels(const Numeric mu_out, const Numeric mu_in, const Numeric azimuth, const Numeric hotspot_angle) {
    using Constant::pi;

    const Numeric sin_in = std::sqrt(std::max(0.0, 1.0 - mu_in * mu_in)), tan_in = sin_in / mu_in;
    const Numeric sin_out = std::sqrt(std::max(0.0, 1.0 - mu_out * mu_out)), tan_out = sin_out / mu_out;
    const Numeric cosine = std::cos(azimuth), sine = std::sin(azimuth);
    const Numeric cos_alpha = std::clamp(mu_in * mu_out - sin_in * sin_out * cosine, -1.0, 1.0);
    const Numeric sin_alpha = std::sqrt(std::max(0.0, 1.0 - cos_alpha * cos_alpha));
    const Numeric alpha     = std::acos(cos_alpha);

    // Ross-Thick
    const Numeric thick   = 4.0 / (3.0 * pi * (mu_in + mu_out)) * ((0.5 * pi - alpha) * cos_alpha + sin_alpha);
    const Numeric degrees = Conversion::rad2deg(alpha), sum = hotspot_angle + degrees;
    volumetric  = thick * (1.0 + hotspot_angle / sum) - 1.0 / 3.0;
    dvolumetric = thick * degrees / (sum * sum);

    // Reciprocal Li-Sparse, of crowns at twice their radius above the ground
    constexpr Numeric height_to_base = 2.0;
    const Numeric     distance_sq    = tan_in * tan_in + tan_out * tan_out + 2.0 * tan_in * tan_out * cosine;
    const Numeric     cos_t = height_to_base * mu_in * mu_out / (mu_in + mu_out) *
                              std::sqrt(std::max(0.0, distance_sq + tan_in * tan_in * tan_out * tan_out * sine * sine));
    const Numeric     t     = cos_t <= 1.0 ? std::acos(cos_t) : 0.0;
    geometric               = (mu_in + mu_out) / (pi * mu_in * mu_out) * (t - std::sin(t) * std::cos(t) - pi) +
                              (1.0 + cos_alpha) / (2.0 * mu_in * mu_out);
  }
};
}  // namespace

void RossLiBRDF::check() const {
  if (not std::isfinite(isotropic) or not std::isfinite(volumetric) or not std::isfinite(geometric) or
      not std::isfinite(hotspot_angle) or not(hotspot_angle > 0.0))
    arts::user_error(
        "The Ross-Li BRDF needs finite kernel weights and a positive hot-spot angle, but the isotropic, volumetric "
        "and geometric weights are {}, {} and {}, and the angle is {} degrees.",
        isotropic,
        volumetric,
        geometric,
        hotspot_angle);
}

Numeric RossLiBRDF::operator()(const Numeric mu_out, const Numeric mu_in, const Numeric azimuth) const {
  const RossLiKernels k(mu_out, mu_in, azimuth, hotspot_angle);
  return std::max(0.0, isotropic + volumetric * k.volumetric + geometric * k.geometric);
}

std::array<Numeric, 4> RossLiBRDF::derivatives(const Numeric mu_out, const Numeric mu_in, const Numeric azimuth) const {
  const RossLiKernels k(mu_out, mu_in, azimuth, hotspot_angle);
  if (not(isotropic + volumetric * k.volumetric + geometric * k.geometric > 0.0)) return {0.0, 0.0, 0.0, 0.0};
  return {1.0, k.volumetric, k.geometric, volumetric * k.dvolumetric};
}

SurfaceDependence RossLiSurfaceScatterer::dependence(const SurfaceSpectralField& surf_spectral_field) const {
  return {.frequency = in_spectral_field({isotropic, volumetric, geometric, hotspot_angle}, surf_spectral_field),
          .azimuth   = true};
}

SurfaceScatteringModelProperties RossLiSurfaceScatterer::get_surface_scattering_model_properties(
    const SurfacePoint&         surf_point,
    const SurfaceSpectralField& surf_spectral_field,
    const Numeric               lat,
    const Numeric               lon,
    const Numeric /*n_above*/,
    const AscendingGrid&                 f_grid,
    const Vector&                        za_inc_grid,
    const Vector&                        aa_inc_grid,
    const Vector&                        za_scat_grid,
    const Vector&                        aa_scat_grid,
    const std::vector<SurfaceParameter>& derivatives) const {
  const auto parameters = model_parameters(
      {isotropic, volumetric, geometric, hotspot_angle}, surf_point, surf_spectral_field, f_grid, lat, lon);

  std::vector<RossLiBRDF> brdf(f_grid.size());
  for (Size iv = 0; iv < brdf.size(); iv++) {
    brdf[iv] = {.isotropic     = parameters[0].values[iv],
                .volumetric    = parameters[1].values[iv],
                .geometric     = parameters[2].values[iv],
                .hotspot_angle = parameters[3].values[iv]};
    brdf[iv].check();
  }

  return diffuse_properties({.value =
                                 [&](Size iv, Numeric mu_out, Numeric mu_in, Numeric azimuth) {
                                   return depolarizing(brdf[iv](mu_out, mu_in, azimuth));
                                 },
                             .derivative =
                                 [&](Size iv, Size ip, Numeric mu_out, Numeric mu_in, Numeric azimuth) {
                                   return depolarizing(brdf[iv].derivatives(mu_out, mu_in, azimuth)[ip]);
                                 }},
                            parameters,
                            derivatives,
                            surf_point,
                            za_inc_grid,
                            aa_inc_grid,
                            za_scat_grid,
                            aa_scat_grid);
}

}  // namespace surface_scattering
