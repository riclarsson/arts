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

/** The BRDF of Hapke [1/sr], in the form of DISORT
 *
 *    w / (4 pi (mu_in + mu_out)) ((1 + B(alpha)) P(alpha) + H(mu_in) H(mu_out) - 1)
 *
 *  with the phase angle alpha, B = B0 h / (h + tan(alpha / 2)),
 *  P = 1 + cos(alpha) / 2 and H(mu) = (1 + 2 mu) / (1 + 2 mu sqrt(1 - w)).
 *
 *  The directions are those of DiffuseBRDF.
 */
struct HapkeBRDF {
  Numeric opposition_amplitude{1.0};  // B0
  Numeric opposition_width{0.06};     // h
  Numeric single_scat_albedo{0.6};    // w

  //! Throws if a parameter is out of its range
  void check() const;

  [[nodiscard]] Numeric operator()(Numeric mu_out, Numeric mu_in, Numeric azimuth) const;

  //! By the parameters, in their order.  That by the single-scattering albedo is infinite where it is 1.
  [[nodiscard]] std::array<Numeric, 3> derivatives(Numeric mu_out, Numeric mu_in, Numeric azimuth) const;
};

/** Hapke (diffuse, depolarizing) surface scattering model, see HapkeBRDF
 *
 * It holds the names of its parameters in the spectral surface field or the
 * surface field, see ModelParameter.
 */
struct HapkeSurfaceScatterer {
  String opposition_amplitude;
  String opposition_width;
  String single_scat_albedo;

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

template <> struct std::formatter<surface_scattering::HapkeSurfaceScatterer> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext>
  FmtContext::iterator format(const surface_scattering::HapkeSurfaceScatterer& v, FmtContext& ctx) const {
    if (tags.names) { return tags.format(ctx, "HapkeSurfaceScatterer"sv); }
    return tags.format(ctx,
                       "HapkeSurfaceScatterer"sv,
                       ": "sv,
                       v.opposition_amplitude,
                       ", "sv,
                       v.opposition_width,
                       ", "sv,
                       v.single_scat_albedo);
  }
};

template <> struct xml_io_stream_name<surface_scattering::HapkeSurfaceScatterer> {
  static constexpr std::string_view name = "HapkeSurfaceScatterer";
};

template <> struct xml_io_stream_aggregate<surface_scattering::HapkeSurfaceScatterer> {
  static constexpr bool value = true;
};
