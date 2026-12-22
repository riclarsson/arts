#pragma once

#include <matpack.h>
#include <rtepack.h>
#include <surf.h>

#include <functional>
#include <vector>

#include "surface_scattering_properties.h"

namespace surface_scattering {

/** The polarization basis of a ray along k, that of the azimuth angle aa [deg] of the ray
 *
 *  A ray that is almost vertical has azimuth 0, whatever the azimuth of k is,
 *  so h is made from the azimuth and not from k.
 *
 *  The sense of the direction that the azimuth belongs to does not matter: it
 *  changes the sign of both vectors, and the Stokes vector is the same.
 */
[[nodiscard]] rtepack::polarization_basis ray_basis(const Vector3& k, Numeric aa);

/** The direction that a surface mirrors into another
 *
 *  Both are zenith and azimuth angles [deg] and point away from the surface,
 *  so for the propagation direction of a reflected ray, this is the direction
 *  to look in for the ray that is reflected.  Its azimuth is 0 if it is
 *  vertical.
 *
 *  @param los        A direction at the surface [deg]
 *  @param surf_point The surface at the same position, for its normal
 */
[[nodiscard]] Vector2 mirror_los(const Vector2& los, const SurfacePoint& surf_point);

/** The geometry of the reflection into a ray by a surface that is a mirror
 *
 *  A reflectance is known in the plane of incidence, as a function of the
 *  incidence angle.  The Stokes vectors of the rays are in the meridional
 *  bases of their zenith and azimuth angles, which are turned from that plane
 *  where the ground slopes across the ray.
 */
struct SpecularReflection {
  /// The angle between the ray and the surface normal [deg], in [0, 90]
  Numeric angle;

  /// The Stokes rotations into and out of the plane of incidence
  Muelmat to_plane;
  Muelmat from_plane;

  /** @param los        Zenith and azimuth angle of the propagation of the reflected ray [deg]
   *  @param surf_point The surface at the same position, for its normal
   */
  SpecularReflection(const Vector2& los, const SurfacePoint& surf_point);

  /// The reflectance from the ray of mirror_los into the ray, of a reflectance R in the plane of incidence
  [[nodiscard]] Muelmat operator()(const Muelmat& R) const;
};

/// The reflectance at every frequency, in the plane of incidence
struct SpecularReflectance {
  MuelmatVector values;

  /// The derivatives by the surface properties that were asked for, each empty if there is no dependence on the property
  std::vector<MuelmatVector> derivatives;
};

/** The properties of a surface that reflects as a mirror, and their derivatives
 *
 *   BRDF_specular       = the reflectance into the scattering direction
 *   emissivity_specular = I4 - BRDF_specular
 *
 * A mirror reflects into a scattering direction from only one direction,
 * mirror_los.  The BRDF is that of this pair for all incoming directions, and
 * the caller selects the direction.  The diffuse tensors stay missing.
 *
 *  @param reflectance Gives the reflectance at an incidence angle [deg]
 */
[[nodiscard]] SurfaceScatteringModelProperties specular_properties(
    const std::function<SpecularReflectance(Numeric angle)>& reflectance,
    const SurfacePoint&                                      surf_point,
    const Vector&                                            za_inc_grid,
    const Vector&                                            aa_inc_grid,
    const Vector&                                            za_scat_grid,
    const Vector&                                            aa_scat_grid);

}  // namespace surface_scattering
