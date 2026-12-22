#pragma once

#include <matpack.h>
#include <surf.h>

#include <functional>
#include <vector>

#include "surface_parameter.h"
#include "surface_scattering_properties.h"

namespace surface_scattering {

/** The BRDF of a diffuse surface at every frequency, and its derivatives
 *
 *  The BRDFs are per steradian and functions of
 *
 *    mu_out   The cosine of the angle between the reflected ray and the surface normal, in (0, 1]
 *    mu_in    The same of the incoming ray, in (0, 1]
 *    azimuth  The azimuth about the surface normal of the reflected less that of the incoming propagation,
 *             counterclockwise as seen from above [rad]
 *
 *  They must be symmetric in the azimuth: the elements between {I, Q} and
 *  {U, V} change sign with it, and the others do not.
 */
struct DiffuseBRDF {
  /// The BRDF at the frequency of index iv
  std::function<Muelmat(Size iv, Numeric mu_out, Numeric mu_in, Numeric azimuth)> value;

  /// The derivative of the BRDF at the frequency of index iv by the parameter of index ip
  std::function<Muelmat(Size iv, Size ip, Numeric mu_out, Numeric mu_in, Numeric azimuth)> derivative;

  /** Whether more than the intensity is reflected
   *
   * The Stokes vectors are then in the meridional bases of the surface normal,
   * where a ray along the normal has the h of rtepack::meridional_basis along
   * the propagation of the incoming ray (of the reflected ray, if the incoming
   * ray is along the normal).
   */
  bool polarized{false};
};

/// The reflection of intensity to intensity alone
[[nodiscard]] Muelmat depolarizing(Numeric reflection);

/** The reflection of isotropic radiation into a direction, its BRDF times mu_in integrated over the hemisphere
 *
 *  The integral is by Gauss-Legendre quadrature with 32 cosines and 32
 *  azimuths on the half circle, which are closest at its ends, the directions
 *  of the glint and of the opposition effect.
 *
 *  @param brdf   The BRDF [1/sr] of mu_out, mu_in and azimuth, as in DiffuseBRDF
 *  @param mu_out The cosine of the direction
 */
[[nodiscard]] Muelmat hemispheric_reflection(const std::function<Muelmat(Numeric, Numeric, Numeric)>& brdf,
                                             Numeric                                                  mu_out);

/** The properties of a diffuse surface, and their derivatives
 *
 *   BRDF_diffuse       = pi times the BRDF per steradian, between the bases of the rays
 *   emissivity_diffuse = I4 - hemispheric_reflection, or only its intensity if only that is reflected
 *
 * The angles are those to the normal of the surface point.  A direction below
 * the horizon of the ground is neither reflected from nor into.  The specular
 * tensors stay missing.
 *
 *  @param brdf        The BRDF
 *  @param parameters  The parameters of the BRDF, by which it has derivatives.  It must not depend on the frequency
 *                     in any other way.
 *  @param derivatives The surface properties to differentiate by
 *  @param surf_point  The surface, for its normal
 */
[[nodiscard]] SurfaceScatteringModelProperties diffuse_properties(const DiffuseBRDF&                   brdf,
                                                                  const std::vector<ModelParameter>&   parameters,
                                                                  const std::vector<SurfaceParameter>& derivatives,
                                                                  const SurfacePoint&                  surf_point,
                                                                  const Vector&                        za_inc_grid,
                                                                  const Vector&                        aa_inc_grid,
                                                                  const Vector&                        za_scat_grid,
                                                                  const Vector&                        aa_scat_grid);

}  // namespace surface_scattering
