#pragma once

#include <format_tags.h>
#include <matpack.h>
#include <surf.h>
#include <surf_spectral_field.h>
#include <xml_io_stream.h>

#include <span>

#include "surface_parameter.h"
#include "surface_scattering_properties.h"

namespace surface_scattering {

/** The reflectance of a flat surface, in the plane of incidence
 *
 * Beyond the critical angle both amplitudes are unimodular, but only to a few
 * ulp, with a residual that depends on the math library.  Do not test the
 * total reflection for exact equality.
 *
 *  @param n1    Refractive index of the medium the radiation propagates in
 *  @param n2    Refractive index of the surface, with a positive imaginary part if it absorbs
 *  @param angle Incidence angle [deg]
 */
[[nodiscard]] Muelmat fresnel_reflectance(Numeric n1, Complex n2, Numeric angle);

/** The derivative of fresnel_reflectance by a change of the refractive index of the surface
 *
 * It is infinite at the critical angle of a surface that does not absorb.  The
 * other parameters are those of fresnel_reflectance.
 *
 *  @param dn2   The change of n2, which is 1 for the derivative by its real part and i for that by its imaginary part
 */
[[nodiscard]] Muelmat fresnel_reflectance_derivative(Numeric n1, Complex n2, Numeric angle, Complex dn2);

/** The refractive index of a surface at every frequency
 *
 *  Throws unless it is finite with a positive real part.
 *
 *  @param parts Its real part and, for a surface that absorbs, its imaginary part
 */
[[nodiscard]] ComplexVector complex_refractive_index(std::span<const ModelParameter> parts);

/** Fresnel (specular) surface scattering model.
 *
 * Shares fresnel_reflectance with the workspace method
 * spectral_surf_reflFlatRealFresnel.  The real and the imaginary part of the
 * refractive index of the surface are properties of the spectral surface field
 * or of the surface field, see ModelParameter.  The refractive index of the
 * medium the radiation propagates in, n1, is a number (default 1.0).
 *
 *   BRDF_specular       = fresnel_reflectance(n1, n2, incidence angle), between the bases of the rays
 *   emissivity_specular = I4 - BRDF_specular
 *
 * The plane of incidence and the incidence angle are those of the scattering
 * direction and the normal of the surface point, see specular_properties.
 * The diffuse tensors stay missing.
 */
struct FresnelSurfaceScatterer {
  /// Name of the (real part of the) refractive index of the surface (medium 2)
  /// in surf_spectral_field or surf_field.  Values must be > 0 (checked when
  /// the properties are computed).
  String refractive_index{};

  /// Refractive index of medium 1 (the medium the radiation propagates in).
  /// Must be > 0.
  Numeric n1{1.0};

  /// Name of the imaginary part of the refractive index of the surface, or
  /// empty for a surface that does not absorb.
  String refractive_index_imag{};

  FresnelSurfaceScatterer() = default;
  explicit FresnelSurfaceScatterer(String refractive_index_, Numeric n1_ = 1.0, String refractive_index_imag_ = {});

  FresnelSurfaceScatterer(const FresnelSurfaceScatterer&)                = default;
  FresnelSurfaceScatterer(FresnelSurfaceScatterer&&) noexcept            = default;
  FresnelSurfaceScatterer& operator=(const FresnelSurfaceScatterer&)     = default;
  FresnelSurfaceScatterer& operator=(FresnelSurfaceScatterer&&) noexcept = default;

  void check_n1() const;

  [[nodiscard]] SurfaceScatteringModelProperties get_surface_scattering_model_properties(
      const SurfacePoint&                  surf_point,
      const SurfaceSpectralField&          surf_spectral_field,
      Numeric                              lat,
      Numeric                              lon,
      const AscendingGrid&                 f_grid,
      const Vector&                        za_inc_grid,
      const Vector&                        aa_inc_grid,
      const Vector&                        za_scat_grid,
      const Vector&                        aa_scat_grid,
      const std::vector<SurfaceParameter>& derivatives = {}) const;

  friend std::ostream& operator<<(std::ostream& os, const FresnelSurfaceScatterer& s);
};

}  // namespace surface_scattering

template <> struct std::formatter<surface_scattering::FresnelSurfaceScatterer> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext>
  FmtContext::iterator format(const surface_scattering::FresnelSurfaceScatterer& v, FmtContext& ctx) const {
    if (tags.names) { return tags.format(ctx, "FresnelSurfaceScatterer"sv); }
    return tags.format(
        ctx, "FresnelSurfaceScatterer"sv, ": "sv, v.n1, ", "sv, v.refractive_index, ", "sv, v.refractive_index_imag);
  }
};

template <> struct xml_io_stream<surface_scattering::FresnelSurfaceScatterer> {
  static constexpr std::string_view type_name = "FresnelSurfaceScatterer";

  static void write(std::ostream&                                      os,
                    const surface_scattering::FresnelSurfaceScatterer& x,
                    bofstream*                                         pbofs = nullptr,
                    std::string_view                                   name  = ""sv);

  static void read(std::istream& is, surface_scattering::FresnelSurfaceScatterer& x, bifstream* pbifs = nullptr);
};
