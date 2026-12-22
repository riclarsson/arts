#pragma once

#include <matpack.h>
#include <surf.h>
#include <surf_spectral_field.h>

#include "surface_scattering_model.h"

namespace surface_scattering {

/** The surface models at a position as a plane-parallel solver sees them
 *
 *  The ground of such a solver is horizontal, so the slope of the surface at
 *  the position is ignored.  The solver is assumed to emit with what the
 *  surface does not reflect, as the models do.
 *
 *  Directions are given by the cosines of their zenith angles, which are
 *  positive for both the upward reflected and the downward incoming radiation.
 *
 *  Keeps references to its input.
 */
class HorizontalSurface {
  const MapOfSurfaceScatteringModel& models;
  const SurfaceSpectralField&        surf_spectral_field;
  SurfacePoint                       surf_point;
  Numeric                            lat, lon;
  Vector                             za_out;
  bool                               has_diffuse;
  MuelmatMatrix                      mirror;

 public:
  /** Throws if no model has a weight at the position, for then there is no surface
   *
   *  @param freq_grid Frequencies of the specular part [Hz]
   *  @param mu_out    Cosines of the reflected directions
   */
  HorizontalSurface(const MapOfSurfaceScatteringModel& models,
                    const SurfaceField&                surf_field,
                    const SurfaceSpectralField&        surf_spectral_field,
                    Numeric                            lat,
                    Numeric                            lon,
                    const AscendingGrid&               freq_grid,
                    const ConstVectorView&             mu_out);

  //! Whether there is a diffuse part
  [[nodiscard]] bool diffuse() const { return has_diffuse; }

  //! Whether there is a specular part
  [[nodiscard]] bool specular() const { return mirror.ncols() > 0; }

  //! The specular reflectance into each reflected direction [freq_grid, mu_out], or without columns if there is none
  [[nodiscard]] const MuelmatMatrix& specular_reflectance() const { return mirror; }

  /** The diffuse BRDF per steradian [mu_out, mu_in, azimuth], for surfaces with a diffuse part
   *
   *  @param freq    The frequency [Hz]
   *  @param mu_in   Cosines of the incoming directions
   *  @param azimuth The azimuth of the reflected less that of the incoming propagation, counterclockwise as seen from
   *                 above [rad]
   */
  [[nodiscard]] MuelmatTensor3 brdf(Numeric freq, const ConstVectorView& mu_in, const ConstVectorView& azimuth) const;
};

}  // namespace surface_scattering
