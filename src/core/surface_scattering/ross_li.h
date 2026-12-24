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

/** The Ross-Li BRDF [1/sr], in the form of DISORT
 *
 *    isotropic + volumetric K_vol + geometric K_geo
 *
 *  with the Ross-Thick kernel K_vol, including the hot-spot factor
 *  1 + 1 / (1 + alpha / hotspot_angle) of the phase angle alpha, and the
 *  reciprocal Li-Sparse kernel K_geo.  The sum is 0 where it would be negative.
 *
 *  The directions are those of DiffuseBRDF.
 */
struct RossLiBRDF {
  Numeric isotropic{0.091};
  Numeric volumetric{0.02};
  Numeric geometric{0.01};
  Numeric hotspot_angle{1.5};  // [deg]

  //! Throws if a parameter is out of its range
  void check() const;

  [[nodiscard]] Numeric operator()(Numeric mu_out, Numeric mu_in, Numeric azimuth) const;

  //! By the parameters, in their order
  [[nodiscard]] std::array<Numeric, 4> derivatives(Numeric mu_out, Numeric mu_in, Numeric azimuth) const;
};

/** Ross-Li (diffuse, depolarizing) surface scattering model, see RossLiBRDF
 *
 * It holds the names of its parameters in the spectral surface field or the
 * surface field, see ModelParameter.
 */
struct RossLiSurfaceScatterer {
  String isotropic;
  String volumetric;
  String geometric;
  String hotspot_angle;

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

template <> struct std::formatter<surface_scattering::RossLiSurfaceScatterer> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext>
  FmtContext::iterator format(const surface_scattering::RossLiSurfaceScatterer& v, FmtContext& ctx) const {
    if (tags.names) { return tags.format(ctx, "RossLiSurfaceScatterer"sv); }
    return tags.format(ctx,
                       "RossLiSurfaceScatterer"sv,
                       ": "sv,
                       v.isotropic,
                       ", "sv,
                       v.volumetric,
                       ", "sv,
                       v.geometric,
                       ", "sv,
                       v.hotspot_angle);
  }
};

template <> struct xml_io_stream_name<surface_scattering::RossLiSurfaceScatterer> {
  static constexpr std::string_view name = "RossLiSurfaceScatterer";
};

template <> struct xml_io_stream_aggregate<surface_scattering::RossLiSurfaceScatterer> {
  static constexpr bool value = true;
};
