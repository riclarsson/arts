#include "cox_munk.h"

#include <arts_constants.h>
#include <arts_conversions.h>
#include <debug.h>
#include <rtepack.h>

#include <algorithm>
#include <cmath>

#include "diffuse.h"
#include "fresnel.h"

namespace surface_scattering {

namespace {
constexpr Numeric calm_variance = 0.003, wind_variance = 0.00512;

//! The shadowing function of a ray, and its derivative by the slope variance
std::pair<Numeric, Numeric> shadow_eta(const Numeric mu, const Numeric variance) {
  const Numeric sine = std::sqrt(std::max(0.0, 1.0 - mu * mu));
  if (sine == 0.0) return {0.0, 0.0};
  const Numeric cotangent = mu / sine;
  const Numeric root      = std::sqrt(variance);
  const Numeric gauss     = std::exp(-cotangent * cotangent / variance) / (std::sqrt(Constant::pi) * cotangent);
  return {0.5 * (root * gauss - std::erfc(cotangent / root)), 0.25 * gauss / root};
}

//! The facet that mirrors the incoming ray into the outgoing ray
struct Facet {
  Numeric angle{};                   // Its incidence angle [deg]
  Numeric density{}, ddensity{};     // The reflection by a perfect mirror, and its derivative by the wind speed
  Muelmat to_plane{}, from_plane{};  // Between the bases of the rays and its plane of incidence

  Facet(const Numeric mu_out, const Numeric mu_in, const Numeric azimuth, const Numeric wind_speed, bool shadowing) {
    const Numeric sin_in  = std::sqrt(std::max(0.0, 1.0 - mu_in * mu_in));
    const Numeric sin_out = std::sqrt(std::max(0.0, 1.0 - mu_out * mu_out));
    const Vector3 k_in{sin_in, 0.0, -mu_in};
    const Vector3 k_out{sin_out * std::cos(azimuth), sin_out * std::sin(azimuth), mu_out};

    const Vector3 bisector = k_out - k_in;
    const Numeric length   = hypot(bisector);
    const Vector3 normal   = bisector / length;

    // The slope density of the facet normal.  mu_in + mu_out is positive, and so is the length.
    const Numeric variance = calm_variance + wind_variance * wind_speed;
    const Numeric mu2      = normal[2] * normal[2];
    const Numeric tan2     = (normal[0] * normal[0] + normal[1] * normal[1]) / mu2;
    density      = std::exp(-tan2 / variance) / (Constant::pi * variance) / (4.0 * mu_in * mu_out * mu2 * mu2);
    Numeric dlog = (tan2 / variance - 1.0) / variance;
    if (shadowing) {
      const auto [eta_in, deta_in]    = shadow_eta(mu_in, variance);
      const auto [eta_out, deta_out]  = shadow_eta(mu_out, variance);
      const Numeric shadow            = 1.0 + eta_in + eta_out;
      density                        /= shadow;
      dlog                           -= (deta_in + deta_out) / shadow;
    }
    ddensity = density * dlog * wind_variance;

    angle = Conversion::acosd(std::min(0.5 * length, Numeric{1}));

    const Vector3 x{1.0, 0.0, 0.0};
    std::tie(to_plane, from_plane) = rtepack::plane_of_incidence_rotation(
        rtepack::meridional_basis(k_in, x), rtepack::meridional_basis(k_out, x), normal);
  }

  [[nodiscard]] Muelmat operator()(const Muelmat& R) const { return from_plane * R * to_plane; }
};
}  // namespace

void CoxMunkBRDF::check() const {
  if (not std::isfinite(wind_speed) or not(wind_speed >= 0.0) or not std::isfinite(refractive_index.real()) or
      not std::isfinite(refractive_index.imag()) or not(refractive_index.real() > 0.0))
    arts::user_error(
        "The Cox-Munk BRDF needs a finite wind speed that is not negative and a finite refractive index with a "
        "positive real part, but they are {} m/s and {}.",
        wind_speed,
        refractive_index);
}

Muelmat CoxMunkBRDF::operator()(const Numeric mu_out, const Numeric mu_in, const Numeric azimuth) const {
  const Facet facet(mu_out, mu_in, azimuth, wind_speed, shadowing);
  return facet.density * facet(fresnel_reflectance(1.0, refractive_index, facet.angle));
}

std::array<Muelmat, 3> CoxMunkBRDF::derivatives(const Numeric mu_out,
                                                const Numeric mu_in,
                                                const Numeric azimuth) const {
  const Facet facet(mu_out, mu_in, azimuth, wind_speed, shadowing);
  const auto  by_index = [&](const Complex dn) {
    return facet.density * facet(fresnel_reflectance_derivative(1.0, refractive_index, facet.angle, dn));
  };
  return {facet.ddensity * facet(fresnel_reflectance(1.0, refractive_index, facet.angle)),
          by_index({1.0, 0.0}),
          by_index({0.0, 1.0})};
}

SurfaceDependence CoxMunkSurfaceScatterer::dependence(const SurfaceSpectralField& surf_spectral_field) const {
  return {.frequency = in_spectral_field({wind_speed, refractive_index, refractive_index_imag}, surf_spectral_field),
          .azimuth   = true};
}

SurfaceScatteringModelProperties CoxMunkSurfaceScatterer::get_surface_scattering_model_properties(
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
  std::vector<String> names{wind_speed, refractive_index};
  if (not refractive_index_imag.empty()) names.push_back(refractive_index_imag);
  const auto          parameters = model_parameters(names, surf_point, surf_spectral_field, f_grid, lat, lon);
  const ComplexVector n          = complex_refractive_index(std::span{parameters}.subspan(1));

  std::vector<CoxMunkBRDF> brdf(f_grid.size());
  for (Size iv = 0; iv < brdf.size(); iv++) {
    brdf[iv] = {.wind_speed = parameters[0].values[iv], .refractive_index = n[iv], .shadowing = shadowing};
    brdf[iv].check();
  }

  return diffuse_properties(
      {.value =
           [&](Size iv, Numeric mu_out, Numeric mu_in, Numeric azimuth) { return brdf[iv](mu_out, mu_in, azimuth); },
       .derivative =
           [&](Size iv, Size ip, Numeric mu_out, Numeric mu_in, Numeric azimuth) {
             return brdf[iv].derivatives(mu_out, mu_in, azimuth)[ip];
           },
       .polarized = true},
      parameters,
      derivatives,
      surf_point,
      za_inc_grid,
      aa_inc_grid,
      za_scat_grid,
      aa_scat_grid);
}

}  // namespace surface_scattering
