#include "diffuse.h"

#include <arts_constants.h>
#include <debug.h>
#include <geodetic.h>
#include <legendre.h>

#include <algorithm>
#include <cmath>

#include "specular.h"

namespace surface_scattering {

namespace {
/** A ray at the surface
 *
 *  A ray is along the normal if the two are parallel in double precision.
 */
struct Ray {
  rtepack::polarization_basis basis;   // Of its zenith and azimuth angles
  Vector3                     ground;  // Its unit vector along the ground, unless it is along the normal
  Numeric                     mu;      // Its cosine to the normal, not positive below the horizon of the ground
  bool                        along_normal;

  //! From a direction [deg] that points away from the surface, and the normal out of the ground
  Ray(const Vector2& los, const Vector3& normal, const bool incoming) {
    const Vector3 out = los2enu(los), k = incoming ? -1.0 * out : out;

    basis        = ray_basis(k, los[1]);
    mu           = std::min(dot(out, normal), Numeric{1});
    ground       = k - dot(k, normal) * normal;
    along_normal = mu == 1.0 or (mu > 0.0 and hypot(ground) <= rtepack::detail::parallel);

    if (along_normal) {
      mu = 1.0;
    } else {
      ground = normalized(ground);
    }
  }

  //! The meridional basis about the normal, with h along x if the ray is along the normal
  [[nodiscard]] rtepack::polarization_basis about(const Vector3& normal, const Vector3& x) const {
    const Vector3 k = cross(basis.first, basis.second);
    const Vector3 h = along_normal ? x : cross(ground, normal);
    return {cross(h, k), h};
  }
};

//! The rays of all pairs of two grids of angles [deg], those of the second changing fastest
std::vector<Ray> rays(const Vector& za, const Vector& aa, const Vector3& normal, const bool incoming) {
  std::vector<Ray> out;
  out.reserve(za.size() * aa.size());
  for (const Numeric z : za)
    for (const Numeric a : aa) out.emplace_back(Vector2{z, a}, normal, incoming);
  return out;
}

//! The geometry of the reflection of a ray into another
struct Reflection {
  Numeric azimuth{0.0};
  Muelmat to_normal{1.0}, from_normal{1.0};  // Between the bases of the rays and those about the surface normal

  Reflection(const Ray& in, const Ray& out, const Vector3& normal, const bool polarized) {
    // The plane of the rays is any if both are along the normal
    const Vector3 x = not in.along_normal ? in.ground : not out.along_normal ? out.ground : out.basis.second;

    if (not in.along_normal and not out.along_normal)
      azimuth = std::atan2(dot(out.ground, cross(normal, x)), dot(out.ground, x));

    if (polarized) {
      to_normal   = rtepack::basis_rotation(in.basis, in.about(normal, x));
      from_normal = rtepack::basis_rotation(out.about(normal, x), out.basis);
    }
  }
};

//! Quadrature on [0, 1] in cosine, weighted by the cosine, and on the full circle by the symmetry of the half circle
struct Hemisphere {
  static constexpr Index n = 32;

  Vector mu, azimuth, mu_weights, azimuth_weights;

  Hemisphere() : mu(n), azimuth(n), mu_weights(n), azimuth_weights(n) {
    Legendre::PositiveDoubleGaussLegendre(mu, mu_weights);
    for (Index i = 0; i < n; i++) {
      const Numeric y    = Constant::pi * mu[i];
      azimuth[i]         = Constant::pi * 0.5 * (1.0 - std::cos(y));
      azimuth_weights[i] = Constant::pi * Constant::pi * std::sin(y) * mu_weights[i];
    }
    mu_weights *= mu;
  }
};
}  // namespace

Muelmat depolarizing(const Numeric reflection) {
  Muelmat out{0.0};
  out[0, 0] = reflection;
  return out;
}

Muelmat hemispheric_reflection(const std::function<Muelmat(Numeric, Numeric, Numeric)>& brdf, const Numeric mu_out) {
  static const Hemisphere quadrature;

  Muelmat out{0.0};
  for (Index i = 0; i < quadrature.n; i++) {
    Muelmat circle{0.0};
    for (Index j = 0; j < quadrature.n; j++)
      circle += quadrature.azimuth_weights[j] * brdf(mu_out, quadrature.mu[i], quadrature.azimuth[j]);
    out += quadrature.mu_weights[i] * circle;
  }

  // The two halves of the circle cancel between {I, Q} and {U, V}
  for (Size i = 0; i < 2; i++)
    for (Size j = 2; j < 4; j++) out[i, j] = out[j, i] = 0.0;
  return out;
}

SurfaceScatteringModelProperties diffuse_properties(const DiffuseBRDF&                   brdf,
                                                    const std::vector<ModelParameter>&   parameters,
                                                    const std::vector<SurfaceParameter>& derivatives,
                                                    const SurfacePoint&                  surf_point,
                                                    const Vector&                        za_inc_grid,
                                                    const Vector&                        aa_inc_grid,
                                                    const Vector&                        za_scat_grid,
                                                    const Vector&                        aa_scat_grid) {
  const Vector3 normal = -1.0 * los2enu(surf_point.normal);
  if (std::isnan(dot(normal, normal)))
    arts::user_error(
        "No reflection by a surface with the normal {:B,}.\n\n"
        "A surface point of a surface field has a normal, but one that is made by hand needs to be given it.",
        surf_point.normal);

  const auto rays_in  = rays(za_inc_grid, aa_inc_grid, normal, true);
  const auto rays_out = rays(za_scat_grid, aa_scat_grid, normal, false);
  const Size nf       = parameters.front().values.size();

  // Whether no parameter differs from the frequency before, and so neither does the BRDF
  std::vector<bool> unchanged(nf, false);
  for (Size iv = 1; iv < nf; iv++)
    unchanged[iv] =
        stdr::all_of(parameters, [iv](const ModelParameter& p) { return p.values[iv] == p.values[iv - 1]; });

  using Kernel = std::function<Muelmat(Size iv, Numeric mu_out, Numeric mu_in, Numeric azimuth)>;

  // Of the BRDF or of a derivative of it, with total what is left of the radiation without reflection
  const auto properties = [&](const Kernel& kernel, const Muelmat& total) {
    SurfaceScatteringModelProperties out;

    auto& f = out.brdf_matrix_diffuse.emplace(
        nf, za_inc_grid.size(), aa_inc_grid.size(), za_scat_grid.size(), aa_scat_grid.size());
    auto& e = out.emissivity_vector_diffuse.emplace(nf, za_scat_grid.size(), aa_scat_grid.size());
    f       = Muelmat{0.0};
    e       = total;

    for (Size i = 0; i < za_scat_grid.size(); i++) {
      for (Size j = 0; j < aa_scat_grid.size(); j++) {
        const Ray& ray_out = rays_out[i * aa_scat_grid.size() + j];
        if (not(ray_out.mu > 0.0)) continue;

        for (Size k = 0; k < za_inc_grid.size(); k++) {
          for (Size l = 0; l < aa_inc_grid.size(); l++) {
            const Ray& ray_in = rays_in[k * aa_inc_grid.size() + l];
            if (not(ray_in.mu > 0.0)) continue;

            const Reflection reflection(ray_in, ray_out, normal, brdf.polarized);
            for (Size iv = 0; iv < nf; iv++) {
              f[iv, k, l, i, j] =
                  unchanged[iv]
                      ? f[iv - 1, k, l, i, j]
                      : Constant::pi * (reflection.from_normal * kernel(iv, ray_out.mu, ray_in.mu, reflection.azimuth) *
                                        reflection.to_normal);
            }
          }
        }

        // The emission is polarized along the meridian of the normal, and turned to the basis of the ray
        const auto    basis = ray_out.about(normal, ray_out.basis.second);
        const Muelmat to    = rtepack::basis_rotation(ray_out.basis, basis);
        const Muelmat from  = rtepack::basis_rotation(basis, ray_out.basis);
        for (Size iv = 0; iv < nf; iv++) {
          if (unchanged[iv]) {
            e[iv, i, j] = e[iv - 1, i, j];
          } else {
            const Muelmat emitted = total - hemispheric_reflection(std::bind_front(std::cref(kernel), iv), ray_out.mu);
            e[iv, i, j]           = brdf.polarized ? from * emitted * to : emitted;
          }
        }
      }
    }
    return out;
  };

  // A surface that reflects only the intensity emits only the intensity
  SurfaceScatteringModelProperties out = properties(brdf.value, brdf.polarized ? Muelmat{1.0} : depolarizing(1.0));

  out.derivatives.resize(derivatives.size());
  for (Size id = 0; id < derivatives.size(); id++) {
    // One property can be several of the parameters
    std::vector<Size> which;
    for (Size ip = 0; ip < parameters.size(); ip++)
      if (parameters[ip].key == derivatives[id].key) which.push_back(ip);
    if (which.empty()) continue;

    out.derivatives[id] = properties(
        [&](const Size iv, const Numeric mu_out, const Numeric mu_in, const Numeric azimuth) {
          Muelmat sum{0.0};
          for (const Size ip : which) sum += brdf.derivative(iv, ip, mu_out, mu_in, azimuth);
          return sum;
        },
        Muelmat{0.0});
  }
  return out;
}

}  // namespace surface_scattering
