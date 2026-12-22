#include "fresnel.h"

#include <arts_conversions.h>
#include <physics_funcs.h>
#include <xml_io_base.h>

#include "rtepack.h"
#include "specular.h"

Muelmat surface_scattering::fresnel_reflectance(const Numeric n1, const Numeric n2, const Numeric angle) {
  const auto [Rv, Rh] = fresnel(Complex{n1}, Complex{n2}, angle);
  return rtepack::fresnel_reflectance(Rv, Rh);
}

Muelmat surface_scattering::fresnel_reflectance_derivative(const Numeric n1, const Numeric n2, const Numeric angle) {
  const auto [Rv, Rh] = fresnel(Complex{n1}, Complex{n2}, angle);

  // Rv = (n2 cos1 - n1 cos2) / (n2 cos1 + n1 cos2) and Rh = (n1 cos1 - n2 cos2) / (n1 cos1 + n2 cos2), with
  // n2 sin2 = n1 sin1, so that n2 d(cos2)/d(n2) = sin2^2 / cos2.  The root is the one of fresnel().
  const Numeric cos1  = Conversion::cosd(angle);
  const Numeric sin2  = n1 * Conversion::sind(angle) / n2;
  const Complex cos2  = std::sqrt(Complex{1.0 - sin2 * sin2});
  const Complex den_v = n2 * cos1 + n1 * cos2;
  const Complex den_h = n1 * cos1 + n2 * cos2;
  const Complex dRv   = 2.0 * n1 * cos1 * (1.0 - 2.0 * sin2 * sin2) / (cos2 * den_v * den_v);
  const Complex dRh   = -2.0 * n1 * cos1 / (cos2 * den_h * den_h);

  // The reflectance is quadratic in the amplitudes, for which a central difference is the derivative
  return 0.5 * (rtepack::fresnel_reflectance(Rv + dRv, Rh + dRh) - rtepack::fresnel_reflectance(Rv - dRv, Rh - dRh));
}

using namespace surface_scattering;

void FresnelSurfaceScatterer::check_n1() const {
  if (not(n1 > 0.0)) arts::user_error("FresnelSurfaceScatterer n1 must be positive, but is {}.", n1);
}

FresnelSurfaceScatterer::FresnelSurfaceScatterer(String refractive_index_, Numeric n1_)
    : refractive_index(std::move(refractive_index_)), n1{n1_} {
  check_n1();
}

SurfaceScatteringModelProperties FresnelSurfaceScatterer::get_surface_scattering_model_properties(
    const SurfacePoint&                  surf_point,
    const SurfaceSpectralField&          surf_spectral_field,
    Numeric                              lat,
    Numeric                              lon,
    const AscendingGrid&                 f_grid,
    const Vector&                        za_inc_grid,
    const Vector&                        aa_inc_grid,
    const Vector&                        za_scat_grid,
    const Vector&                        aa_scat_grid,
    const std::vector<SurfaceParameter>& derivatives) const {
  check_n1();

  const ModelParameter n2(refractive_index, surf_point, surf_spectral_field, f_grid, lat, lon);
  for (Size iv = 0; iv < f_grid.size(); iv++) {
    if (not(n2.values[iv] > 0.0))
      arts::user_error("Refractive index must be positive, but {} (f={}).", n2.values[iv], f_grid[iv]);
  }

  const auto reflectance = [&](const Numeric angle) {
    SpecularReflectance R{.values = MuelmatVector(f_grid.size()), .derivatives = {}};
    for (Size iv = 0; iv < f_grid.size(); iv++) R.values[iv] = fresnel_reflectance(n1, n2.values[iv], angle);

    R.derivatives.resize(derivatives.size());
    for (Size k = 0; k < derivatives.size(); k++) {
      if (derivatives[k].key != n2.key) continue;
      R.derivatives[k].resize(f_grid.size());
      for (Size iv = 0; iv < f_grid.size(); iv++) {
        R.derivatives[k][iv] = fresnel_reflectance_derivative(n1, n2.values[iv], angle);
      }
    }
    return R;
  };

  return specular_properties(reflectance, surf_point, za_inc_grid, aa_inc_grid, za_scat_grid, aa_scat_grid);
}

std::ostream& operator<<(std::ostream& os, [[maybe_unused]] const FresnelSurfaceScatterer& s) {
  return os << std::format("FresnelSurfaceScatterer n1={}", s.n1);
}

void xml_io_stream<FresnelSurfaceScatterer>::write(std::ostream&                  os,
                                                   const FresnelSurfaceScatterer& x,
                                                   bofstream*                     pbofs,
                                                   std::string_view               name) {
  XMLTag tag(type_name, "name", name);
  tag.write_to_stream(os);

  xml_write_to_stream(os, x.n1, pbofs, "n1"sv);
  xml_write_to_stream(os, x.refractive_index, pbofs);

  tag.write_to_end_stream(os);
}

void xml_io_stream<FresnelSurfaceScatterer>::read(std::istream& is, FresnelSurfaceScatterer& x, bifstream* pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  xml_read_from_stream(is, x.n1, pbifs);
  xml_read_from_stream(is, x.refractive_index, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(type_name);
}
