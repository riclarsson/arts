#pragma once

#include <format_tags.h>
#include <matpack.h>
#include <surf.h>
#include <surf_spectral_field.h>
#include <xml_io_stream.h>

#include "surface_parameter.h"
#include "surface_scattering_properties.h"

namespace surface_scattering {

/** Flat-scalar (specular) surface scattering model.
 *
 * An isotropic mirror: a power reflectance has no phase between the two
 * polarizations.  The scalar reflectivity R in [0, 1] is a property of the
 * spectral surface field or of the surface field, see ModelParameter.
 *
 *   BRDF_specular       = rtepack::power_reflectance(R) = diag(R, R, -R, -R) in the plane of incidence, at all angles
 *   emissivity_specular = I4 - BRDF_specular
 *
 * The diffuse tensors stay missing.
 */
struct FlatScalarSurfaceScatterer {
  /// Name of the scalar reflectivity in surf_spectral_field or surf_field.
  /// Values must be in [0, 1].
  String reflectivity{};

  FlatScalarSurfaceScatterer() = default;
  explicit FlatScalarSurfaceScatterer(String reflectivity_);

  FlatScalarSurfaceScatterer(const FlatScalarSurfaceScatterer&)                = default;
  FlatScalarSurfaceScatterer(FlatScalarSurfaceScatterer&&) noexcept            = default;
  FlatScalarSurfaceScatterer& operator=(const FlatScalarSurfaceScatterer&)     = default;
  FlatScalarSurfaceScatterer& operator=(FlatScalarSurfaceScatterer&&) noexcept = default;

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

  friend std::ostream& operator<<(std::ostream& os, const FlatScalarSurfaceScatterer& s);
};

}  // namespace surface_scattering

template <> struct std::formatter<surface_scattering::FlatScalarSurfaceScatterer> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext>
  FmtContext::iterator format(const surface_scattering::FlatScalarSurfaceScatterer& v, FmtContext& ctx) const {
    if (tags.names) { return tags.format(ctx, "FlatScalarSurfaceScatterer"sv); }
    return tags.format(ctx, "FlatScalarSurfaceScatterer"sv, ": "sv, v.reflectivity);
  }
};

template <> struct xml_io_stream<surface_scattering::FlatScalarSurfaceScatterer> {
  static constexpr std::string_view type_name = "FlatScalarSurfaceScatterer";

  static void write(std::ostream&                                         os,
                    const surface_scattering::FlatScalarSurfaceScatterer& x,
                    bofstream*                                            pbofs = nullptr,
                    std::string_view                                      name  = ""sv);

  static void read(std::istream& is, surface_scattering::FlatScalarSurfaceScatterer& x, bifstream* pbifs = nullptr);
};
