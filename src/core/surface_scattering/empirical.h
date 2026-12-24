#pragma once

#include <format_tags.h>
#include <matpack.h>
#include <surf.h>
#include <telsem.h>
#include <tessem.h>
#include <xml_io_stream_aggregate.h>

#include "specular.h"
#include "surface_parameter.h"
#include "surface_scattering_properties.h"

namespace surface_scattering {

/// The surface properties that TESSEM reads, besides the surface temperature
inline const SurfacePropertyTag tessem_wind_speed{"wind speed"};
inline const SurfacePropertyTag tessem_salinity{"salinity"};

/** The reflectance of an ocean surface by TESSEM, in the plane of incidence, and its derivatives
 *
 *  The derivatives by the surface temperature, the wind speed and the salinity
 *  are difference quotients with the perturbations d.
 *
 *  @param neth        Network of the horizontal emissivity
 *  @param netv        Network of the vertical emissivity
 *  @param f_grid      Frequencies [Hz]
 *  @param angle       Incidence angle [deg]
 *  @param surf_point  The surface, for its temperature, "wind speed" [m/s] and "salinity" [kg/kg]
 *  @param derivatives The surface properties to differentiate by
 */
[[nodiscard]] SpecularReflectance tessem_reflectance(const TessemNN&                      neth,
                                                     const TessemNN&                      netv,
                                                     const AscendingGrid&                 f_grid,
                                                     Numeric                              angle,
                                                     const SurfacePoint&                  surf_point,
                                                     const std::vector<SurfaceParameter>& derivatives);

/** The reflectance of a land surface by TELSEM, in the plane of incidence
 *
 *  @param atlas        The atlas
 *  @param lat          Latitude [deg]
 *  @param lon          Longitude [deg]
 *  @param frequency    Frequency [Hz]
 *  @param angle        Incidence angle [deg]
 *  @param max_distance Largest distance to the nearest atlas cell [deg], or negative to demand the cell itself
 */
[[nodiscard]] Muelmat telsem_reflectance(
    const TelsemAtlas& atlas, Numeric lat, Numeric lon, Numeric frequency, Numeric angle, Numeric max_distance);

/// TESSEM (specular) ocean surface scattering model, see tessem_reflectance
struct TessemSurfaceScatterer {
  /// Network of the horizontal emissivity
  TessemNN neth;

  /// Network of the vertical emissivity
  TessemNN netv;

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

/// TELSEM (specular) land surface scattering model, see telsem_reflectance
struct TelsemSurfaceScatterer {
  /// The atlas
  TelsemAtlas atlas;

  /// Largest distance to the nearest atlas cell [deg], or negative to demand the cell itself
  Numeric max_distance{-1.0};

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

template <> struct std::formatter<surface_scattering::TessemSurfaceScatterer> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext>
  FmtContext::iterator format(const surface_scattering::TessemSurfaceScatterer& v, FmtContext& ctx) const {
    if (tags.names) { return tags.format(ctx, "TessemSurfaceScatterer"sv); }
    return tags.format(ctx, "TessemSurfaceScatterer"sv, ": "sv, v.neth, ", "sv, v.netv);
  }
};

template <> struct std::formatter<surface_scattering::TelsemSurfaceScatterer> {
  format_tags tags;

  [[nodiscard]] constexpr auto& inner_fmt() { return *this; }
  [[nodiscard]] constexpr auto& inner_fmt() const { return *this; }

  constexpr std::format_parse_context::iterator parse(std::format_parse_context& ctx) {
    return parse_format_tags(tags, ctx);
  }

  template <class FmtContext>
  FmtContext::iterator format(const surface_scattering::TelsemSurfaceScatterer& v, FmtContext& ctx) const {
    if (tags.names) { return tags.format(ctx, "TelsemSurfaceScatterer"sv); }
    return tags.format(ctx, "TelsemSurfaceScatterer"sv, ": "sv, v.max_distance, ", "sv, v.atlas);
  }
};

template <> struct xml_io_stream_name<surface_scattering::TessemSurfaceScatterer> {
  static constexpr std::string_view name = "TessemSurfaceScatterer";
};

template <> struct xml_io_stream_aggregate<surface_scattering::TessemSurfaceScatterer> {
  static constexpr bool value = true;
};

template <> struct xml_io_stream_name<surface_scattering::TelsemSurfaceScatterer> {
  static constexpr std::string_view name = "TelsemSurfaceScatterer";
};

template <> struct xml_io_stream_aggregate<surface_scattering::TelsemSurfaceScatterer> {
  static constexpr bool value = true;
};
