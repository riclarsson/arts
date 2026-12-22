#include "specular.h"

#include <arts_conversions.h>
#include <debug.h>
#include <geodetic.h>

#include <algorithm>
#include <cmath>
#include <tuple>

#include "rtepack.h"

namespace surface_scattering {

namespace {
/** The polarization basis of a ray along k, that of the azimuth angle aa [deg] of the ray
 *
 *  A ray that is almost vertical has azimuth 0, whatever the azimuth of k is,
 *  so h is made from the azimuth and not from k.
 *
 *  The sense of the direction that the azimuth belongs to does not matter: it
 *  changes the sign of both vectors, and the Stokes vector is the same.
 */
rtepack::polarization_basis basis(const Vector3& k, const Numeric aa) {
  Vector3 h{Conversion::cosd(aa), -Conversion::sind(aa), 0.0};
  h = normalized(h - dot(h, k) * k);
  return {cross(h, k), h};
}
}  // namespace

Vector2 mirror_los(const Vector2& los, const SurfacePoint& surf_point) {
  const Vector3 k = los2enu(los), n = los2enu(surf_point.normal);

  if (std::isnan(dot(k, n)))
    arts::user_error(
        "No reflection into the zenith and azimuth angles {:B,} by a surface with the normal {:B,}.\n\n"
        "A surface point of a surface field has a normal, but one that is made by hand needs to be given it.",
        los,
        surf_point.normal);

  Vector2 out = enu2los(normalized(2.0 * dot(n, k) * n - k));
  if (is_vertical_los(out)) out[1] = 0.0;
  return out;
}

SpecularReflection::SpecularReflection(const Vector2& los, const SurfacePoint& surf_point) {
  const Vector2 los_in = mirror_los(los, surf_point);
  const Vector3 k_out = los2enu(los), n = los2enu(surf_point.normal);
  const Vector3 k_in = normalized(k_out - 2.0 * dot(k_out, n) * n);

  angle = Conversion::acosd(std::min(std::abs(dot(k_out, n)), Numeric{1}));
  std::tie(to_plane, from_plane) =
      rtepack::plane_of_incidence_rotation(basis(k_in, los_in[1]), basis(k_out, los[1]), n);
}

Muelmat SpecularReflection::operator()(const Muelmat& R) const { return from_plane * R * to_plane; }

SurfaceScatteringModelProperties specular_properties(
    const std::function<SpecularReflectance(Numeric angle)>& reflectance,
    const SurfacePoint&                                      surf_point,
    const Vector&                                            za_inc_grid,
    const Vector&                                            aa_inc_grid,
    const Vector&                                            za_scat_grid,
    const Vector&                                            aa_scat_grid) {
  const Size nzi = za_inc_grid.size(), nai = aa_inc_grid.size(), nzs = za_scat_grid.size(), nas = aa_scat_grid.size();

  // The BRDF and what is left of the radiation, the total less the reflected, into the scattering direction (i, j)
  const auto set = [&](SurfaceScatteringModelProperties& properties,
                       const SpecularReflection&         reflection,
                       const MuelmatVector&              R,
                       const Muelmat&                    total,
                       const Size                        i,
                       const Size                        j) {
    if (not properties.brdf_matrix_specular) {
      properties.brdf_matrix_specular.emplace(R.size(), nzi, nai, nzs, nas);
      properties.emissivity_vector_specular.emplace(R.size(), nzs, nas);
    }

    for (Size iv = 0; iv < R.size(); iv++) {
      const Muelmat R_los                                        = reflection(R[iv]);
      (*properties.brdf_matrix_specular)[iv, joker, joker, i, j] = R_los;
      (*properties.emissivity_vector_specular)[iv, i, j]         = total - R_los;
    }
  };

  SurfaceScatteringModelProperties out;
  for (Size i = 0; i < nzs; i++) {
    for (Size j = 0; j < nas; j++) {
      const SpecularReflection  reflection({za_scat_grid[i], aa_scat_grid[j]}, surf_point);
      const SpecularReflectance R = reflectance(reflection.angle);

      set(out, reflection, R.values, Muelmat{1.0}, i, j);

      out.derivatives.resize(R.derivatives.size());
      for (Size k = 0; k < R.derivatives.size(); k++) {
        if (not R.derivatives[k].empty()) set(out.derivatives[k], reflection, R.derivatives[k], Muelmat{0.0}, i, j);
      }
    }
  }

  return out;
}

}  // namespace surface_scattering
