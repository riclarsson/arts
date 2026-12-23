#include "hapke.h"

#include <arts_constants.h>
#include <debug.h>

#include <algorithm>
#include <cmath>

#include "diffuse.h"

namespace surface_scattering {

namespace {
//! What the BRDF and its derivatives have in common
struct HapkeTerms {
  Numeric phase, tangent, gamma, h_in, h_out, scale;

  HapkeTerms(const Numeric mu_out, const Numeric mu_in, const Numeric azimuth, const Numeric single_scat_albedo) {
    const Numeric sin_out   = std::sqrt(std::max(0.0, 1.0 - mu_out * mu_out));
    const Numeric sin_in    = std::sqrt(std::max(0.0, 1.0 - mu_in * mu_in));
    const Numeric cos_alpha = std::clamp(mu_out * mu_in - sin_out * sin_in * std::cos(azimuth), -1.0, 1.0);

    phase   = 1.0 + 0.5 * cos_alpha;
    tangent = std::tan(0.5 * std::acos(cos_alpha));
    gamma   = std::sqrt(1.0 - single_scat_albedo);
    h_in    = (1.0 + 2.0 * mu_in) / (1.0 + 2.0 * mu_in * gamma);
    h_out   = (1.0 + 2.0 * mu_out) / (1.0 + 2.0 * mu_out * gamma);
    scale   = 1.0 / (4.0 * Constant::pi * (mu_out + mu_in));
  }
};
}  // namespace

void HapkeBRDF::check() const {
  if (not std::isfinite(opposition_amplitude) or not(opposition_width >= 0.0) or not std::isfinite(opposition_width) or
      not(single_scat_albedo >= 0.0 and single_scat_albedo <= 1.0))
    arts::user_error(
        "The Hapke BRDF needs a finite opposition amplitude, an opposition width that is not negative, and a "
        "single-scattering albedo in [0, 1], but they are {}, {} and {}.",
        opposition_amplitude,
        opposition_width,
        single_scat_albedo);
}

Numeric HapkeBRDF::operator()(const Numeric mu_out, const Numeric mu_in, const Numeric azimuth) const {
  const HapkeTerms x(mu_out, mu_in, azimuth, single_scat_albedo);
  const Numeric    opposition =
      opposition_width == 0.0 ? 0.0 : opposition_amplitude * opposition_width / (opposition_width + x.tangent);
  return single_scat_albedo * x.scale * ((1.0 + opposition) * x.phase + x.h_in * x.h_out - 1.0);
}

std::array<Numeric, 3> HapkeBRDF::derivatives(const Numeric mu_out, const Numeric mu_in, const Numeric azimuth) const {
  const HapkeTerms x(mu_out, mu_in, azimuth, single_scat_albedo);
  const Numeric    sum   = opposition_width + x.tangent;
  const Numeric    shape = opposition_width == 0.0 ? 0.0 : opposition_width / sum;

  // H depends on the albedo by gamma, with dH / dgamma = -2 mu H / (1 + 2 mu gamma)
  const Numeric dlogh_dgamma =
      -2.0 * mu_in / (1.0 + 2.0 * mu_in * x.gamma) - 2.0 * mu_out / (1.0 + 2.0 * mu_out * x.gamma);
  const Numeric dgamma = -0.5 / x.gamma;

  return {single_scat_albedo * x.scale * shape * x.phase,
          single_scat_albedo * x.scale * opposition_amplitude * x.tangent / (sum * sum) * x.phase,
          x.scale * ((1.0 + opposition_amplitude * shape) * x.phase + x.h_in * x.h_out - 1.0 +
                     single_scat_albedo * x.h_in * x.h_out * dlogh_dgamma * dgamma)};
}

SurfaceDependence HapkeSurfaceScatterer::dependence(const SurfaceSpectralField& surf_spectral_field) const {
  return {
      .frequency = in_spectral_field({opposition_amplitude, opposition_width, single_scat_albedo}, surf_spectral_field),
      .azimuth   = true};
}

SurfaceScatteringModelProperties HapkeSurfaceScatterer::get_surface_scattering_model_properties(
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
      {opposition_amplitude, opposition_width, single_scat_albedo}, surf_point, surf_spectral_field, f_grid, lat, lon);

  std::vector<HapkeBRDF> brdf(f_grid.size());
  for (Size iv = 0; iv < brdf.size(); iv++) {
    brdf[iv] = {.opposition_amplitude = parameters[0].values[iv],
                .opposition_width     = parameters[1].values[iv],
                .single_scat_albedo   = parameters[2].values[iv]};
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
