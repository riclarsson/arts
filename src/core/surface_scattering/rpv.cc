#include "rpv.h"

#include <arts_constants.h>
#include <debug.h>

#include <algorithm>
#include <cmath>

#include "diffuse.h"

namespace surface_scattering {

namespace {
//! The factors of the BRDF
struct RPVTerms {
  Numeric mu, cos_alpha, base, phase, distance;

  RPVTerms(const Numeric mu_out, const Numeric mu_in, const Numeric azimuth, const Numeric g) {
    const Numeric sin_in = std::sqrt(std::max(0.0, 1.0 - mu_in * mu_in)), tan_in = sin_in / mu_in;
    const Numeric sin_out = std::sqrt(std::max(0.0, 1.0 - mu_out * mu_out)), tan_out = sin_out / mu_out;
    const Numeric cosine = std::cos(azimuth);

    mu        = mu_in * mu_out * (mu_in + mu_out);
    cos_alpha = std::clamp(mu_in * mu_out - sin_in * sin_out * cosine, -1.0, 1.0);
    base      = 1.0 + g * g + 2.0 * g * cos_alpha;
    phase     = (1.0 - g * g) / (base * std::sqrt(base));
    distance  = std::sqrt(std::max(0.0, tan_in * tan_in + tan_out * tan_out + 2.0 * tan_in * tan_out * cosine));
  }
};
}  // namespace

void RPVBRDF::check() const {
  if (not std::isfinite(rho0) or not std::isfinite(kappa) or not std::isfinite(hotspot) or rho0 < 0.0 or
      hotspot < 0.0 or not(asymmetry > -1.0 and asymmetry < 1.0))
    arts::user_error(
        "The RPV BRDF needs finite parameters, a rho0 and a hotspot that are not negative, and an asymmetry in "
        "(-1, 1), but rho0 is {}, kappa is {}, the asymmetry is {} and the hotspot is {}.",
        rho0,
        kappa,
        asymmetry,
        hotspot);
}

Numeric RPVBRDF::operator()(const Numeric mu_out, const Numeric mu_in, const Numeric azimuth) const {
  const RPVTerms x(mu_out, mu_in, azimuth, asymmetry);
  return rho0 * std::pow(x.mu, kappa - 1.0) * x.phase * (1.0 + (1.0 - hotspot) / (1.0 + x.distance));
}

std::array<Numeric, 4> RPVBRDF::derivatives(const Numeric mu_out, const Numeric mu_in, const Numeric azimuth) const {
  const RPVTerms x(mu_out, mu_in, azimuth, asymmetry);
  const Numeric  minnaert = std::pow(x.mu, kappa - 1.0);
  const Numeric  peak     = 1.0 + (1.0 - hotspot) / (1.0 + x.distance);
  const Numeric  dphase =
      -2.0 * asymmetry / (x.base * std::sqrt(x.base)) - 3.0 * x.phase * (asymmetry + x.cos_alpha) / x.base;

  return {minnaert * x.phase * peak,
          rho0 * minnaert * std::log(x.mu) * x.phase * peak,
          rho0 * minnaert * dphase * peak,
          -rho0 * minnaert * x.phase / (1.0 + x.distance)};
}

SurfaceDependence RPVSurfaceScatterer::dependence(const SurfaceSpectralField& surf_spectral_field) const {
  return {.frequency = in_spectral_field({rho0, kappa, asymmetry, hotspot}, surf_spectral_field), .azimuth = true};
}

SurfaceScatteringModelProperties RPVSurfaceScatterer::get_surface_scattering_model_properties(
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
  const auto parameters =
      model_parameters({rho0, kappa, asymmetry, hotspot}, surf_point, surf_spectral_field, f_grid, lat, lon);

  std::vector<RPVBRDF> brdf(f_grid.size());
  for (Size iv = 0; iv < brdf.size(); iv++) {
    brdf[iv] = {.rho0      = parameters[0].values[iv],
                .kappa     = parameters[1].values[iv],
                .asymmetry = parameters[2].values[iv],
                .hotspot   = parameters[3].values[iv]};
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
