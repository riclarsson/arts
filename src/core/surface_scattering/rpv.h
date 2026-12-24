#pragma once

#include <format_tags.h>
#include <matpack.h>
#include <surf.h>
#include <surf_spectral_field.h>
#include <xml_io_stream_aggregate.h>

#include <array>

#include "surface_parameter.h"
#include "surface_scattering_properties.h"

namespace surface_scattering {

/** The BRDF of Rahman, Pinty and Verstraete [1/sr], in the form of DISORT
 *
 *    rho0 (mu_in mu_out (mu_in + mu_out))^(k - 1) F(alpha) (1 + (1 - h) / (1 + G))
 *
 *  with the phase angle alpha,
 *  F = (1 - g^2) / (1 + g^2 + 2 g cos(alpha))^(3/2) and
 *  G^2 = tan^2(theta_in) + tan^2(theta_out) + 2 tan(theta_in) tan(theta_out) cos(azimuth).
 *
 *  The directions are those of DiffuseBRDF.
 */
struct RPVBRDF {
  Numeric rho0{0.027};
  Numeric kappa{0.647};       // k
  Numeric asymmetry{-0.169};  // g
  Numeric hotspot{0.1};       // h

  //! Throws if a parameter is out of its range
  void check() const;

  [[nodiscard]] Numeric operator()(Numeric mu_out, Numeric mu_in, Numeric azimuth) const;

  //! By the parameters, in their order
  [[nodiscard]] std::array<Numeric, 4> derivatives(Numeric mu_out, Numeric mu_in, Numeric azimuth) const;
};

/** RPV (diffuse, depolarizing) surface scattering model, see RPVBRDF
 *
 * It holds the names of its parameters in the spectral surface field or the
 * surface field, see ModelParameter.
 */
struct RPVSurfaceScatterer {
  String rho0;
  String kappa;
  String asymmetry;
  String hotspot;

  /// The names of the surface properties that the model reads
  [[nodiscard]] std::vector<String> parameters() const;

  /// What the reflection changes with, besides the angles to the normal
  [[nodiscard]] SurfaceDependence dependence(const SurfaceSpectralField& surf_spectral_field) const;

  [[nodiscard]] SurfaceScatteringModelProperties get_surface_scattering_model_properties(
      const SurfacePoint&                  surf_point,
      const SurfaceSpectralField&          surf_spectral_field,
      Numeric                              lat,
      Numeric                              lon,
      Numeric                              n_above,
      const AscendingGrid&                 f_grid,
      const Vector&                        za_inc_grid,
      const Vector&                        aa_inc_grid,
      const Vector&                        za_scat_grid,
      const Vector&                        aa_scat_grid,
      const std::vector<SurfaceParameter>& derivatives = {}) const;
};

}  // namespace surface_scattering

template <> struct std::formatter<surface_scattering::RPVSurfaceScatterer> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext>
  FmtContext::iterator format(const surface_scattering::RPVSurfaceScatterer& v, FmtContext& ctx) const {
    if (tags.names) { return tags.format(ctx, "RPVSurfaceScatterer"sv); }
    return tags.format(
        ctx, "RPVSurfaceScatterer"sv, ": "sv, v.rho0, ", "sv, v.kappa, ", "sv, v.asymmetry, ", "sv, v.hotspot);
  }
};

template <> struct xml_io_stream_name<surface_scattering::RPVSurfaceScatterer> {
  static constexpr std::string_view name = "RPVSurfaceScatterer";
};

template <> struct xml_io_stream_aggregate<surface_scattering::RPVSurfaceScatterer> {
  static constexpr bool value = true;
};
