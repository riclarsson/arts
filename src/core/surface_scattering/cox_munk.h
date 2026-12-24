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

/** The polarized BRDF of Cox and Munk [1/sr], of the facets of a rough ocean
 *
 *    P(theta_n) / (4 mu_in mu_out cos^4(theta_n)) S R
 *
 *  with the isotropic distribution P of the facet slopes, of which the
 *  variance is 0.003 + 0.00512 wind_speed, the tilt theta_n and the Fresnel
 *  reflectance R of the facet that mirrors the one ray into the other, between
 *  the polarization bases of the rays, and the shadowing S of facets by each
 *  other, or 1 without shadowing.
 *
 *  The directions, and the polarization bases, are those of DiffuseBRDF.
 */
struct CoxMunkBRDF {
  Numeric wind_speed{5.0};         // [m/s]
  Complex refractive_index{1.34};  // Relative to that of the air, with a positive imaginary part if it absorbs
  bool    shadowing{true};

  //! Throws if a parameter is out of its range
  void check() const;

  [[nodiscard]] Muelmat operator()(Numeric mu_out, Numeric mu_in, Numeric azimuth) const;

  //! By the wind speed, and by the real and the imaginary part of the refractive index
  [[nodiscard]] std::array<Muelmat, 3> derivatives(Numeric mu_out, Numeric mu_in, Numeric azimuth) const;
};

/** Cox-Munk (diffuse, polarized) ocean surface scattering model, see CoxMunkBRDF
 *
 * It holds the names of its parameters in the spectral surface field or the
 * surface field, see ModelParameter.
 */
struct CoxMunkSurfaceScatterer {
  String wind_speed;
  String refractive_index;

  /// Empty for a surface that does not absorb
  String refractive_index_imag;

  /// Whether the facets shadow each other
  bool shadowing{true};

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

template <> struct std::formatter<surface_scattering::CoxMunkSurfaceScatterer> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext>
  FmtContext::iterator format(const surface_scattering::CoxMunkSurfaceScatterer& v, FmtContext& ctx) const {
    if (tags.names) { return tags.format(ctx, "CoxMunkSurfaceScatterer"sv); }
    return tags.format(ctx,
                       "CoxMunkSurfaceScatterer"sv,
                       ": "sv,
                       v.wind_speed,
                       ", "sv,
                       v.refractive_index,
                       ", "sv,
                       v.refractive_index_imag,
                       ", "sv,
                       v.shadowing);
  }
};

template <> struct xml_io_stream_name<surface_scattering::CoxMunkSurfaceScatterer> {
  static constexpr std::string_view name = "CoxMunkSurfaceScatterer";
};

template <> struct xml_io_stream_aggregate<surface_scattering::CoxMunkSurfaceScatterer> {
  static constexpr bool value = true;
};
