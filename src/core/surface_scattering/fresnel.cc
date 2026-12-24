#include "fresnel.h"

#include <arts_conversions.h>
#include <physics_funcs.h>
#include <xml_io_base.h>

#include "rtepack.h"
#include "specular.h"

Muelmat surface_scattering::fresnel_reflectance(const Numeric n1, const Complex n2, const Numeric angle) {
  const auto [Rv, Rh] = fresnel(Complex{n1}, n2, angle);
  return rtepack::fresnel_reflectance(Rv, Rh);
}

Muelmat surface_scattering::fresnel_reflectance_derivative(const Numeric n1,
                                                           const Complex n2,
                                                           const Numeric angle,
                                                           const Complex dn2) {
  const auto [Rv, Rh] = fresnel(Complex{n1}, n2, angle);

  // Rv = (n2 cos1 - n1 cos2) / (n2 cos1 + n1 cos2) and Rh = (n1 cos1 - n2 cos2) / (n1 cos1 + n2 cos2), with
  // n2 sin2 = n1 sin1, so that n2 d(cos2)/d(n2) = sin2^2 / cos2.  The root is the one of fresnel().
  const Numeric cos1 = Conversion::cosd(angle);
  const Complex sin2 = n1 * Conversion::sind(angle) / n2;
  Complex       cos2 = std::sqrt(1.0 - sin2 * sin2);
  if (cos2.real() < 0.0 or (cos2.real() == 0.0 and cos2.imag() < 0.0)) cos2 = -cos2;

  const Complex den_v = n2 * cos1 + n1 * cos2;
  const Complex den_h = n1 * cos1 + n2 * cos2;
  const Complex dRv   = dn2 * 2.0 * n1 * cos1 * (1.0 - 2.0 * sin2 * sin2) / (cos2 * den_v * den_v);
  const Complex dRh   = dn2 * -2.0 * n1 * cos1 / (cos2 * den_h * den_h);

  // The reflectance is quadratic in the amplitudes, for which a central difference is the derivative
  return 0.5 * (rtepack::fresnel_reflectance(Rv + dRv, Rh + dRh) - rtepack::fresnel_reflectance(Rv - dRv, Rh - dRh));
}

ComplexVector surface_scattering::complex_refractive_index(const std::span<const ModelParameter> parts) {
  const Vector& real = parts.front().values;

  ComplexVector out(real.size());
  for (Size iv = 0; iv < out.size(); iv++) {
    out[iv] = {real[iv], parts.size() > 1 ? parts.back().values[iv] : 0.0};
    if (not(out[iv].real() > 0.0) or not std::isfinite(out[iv].real()) or not std::isfinite(out[iv].imag()))
      arts::user_error("The refractive index of a surface must be finite with a positive real part, but is {}.",
                       out[iv]);
  }
  return out;
}

using namespace surface_scattering;

Numeric FresnelSurfaceScatterer::incident_index(const Numeric n_above) const {
  const Numeric n = n1.value_or(n_above);
  if (not(n > 0.0)) arts::user_error("The refractive index above a Fresnel surface must be positive, but is {}.", n);
  return n;
}

FresnelSurfaceScatterer::FresnelSurfaceScatterer(String                 refractive_index_,
                                                 std::optional<Numeric> n1_,
                                                 String                 refractive_index_imag_)
    : refractive_index(std::move(refractive_index_)),
      n1{n1_},
      refractive_index_imag(std::move(refractive_index_imag_)) {
  std::ignore = incident_index(1.0);
}

std::vector<String> FresnelSurfaceScatterer::parameters() const {
  std::vector<String> out{refractive_index};
  if (not refractive_index_imag.empty()) out.push_back(refractive_index_imag);
  return out;
}

SurfaceDependence FresnelSurfaceScatterer::dependence(const SurfaceSpectralField& surf_spectral_field) const {
  return {.frequency = in_spectral_field(parameters(), surf_spectral_field), .azimuth = false};
}

SurfaceScatteringModelProperties FresnelSurfaceScatterer::get_surface_scattering_model_properties(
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
    const std::vector<SurfaceParameter>& derivatives) const {
  const Numeric n_in = incident_index(n_above);

  const auto          parts = model_parameters(parameters(), surf_point, surf_spectral_field, f_grid, lat, lon);
  const ComplexVector n2    = complex_refractive_index(parts);

  const auto reflectance = [&](const Numeric angle) {
    SpecularReflectance R{.values = MuelmatVector(f_grid.size()), .derivatives = {}};
    for (Size iv = 0; iv < f_grid.size(); iv++) R.values[iv] = fresnel_reflectance(n_in, n2[iv], angle);

    R.derivatives.resize(derivatives.size());
    for (Size k = 0; k < derivatives.size(); k++) {
      Complex dn2{0.0};
      if (derivatives[k].key == parts.front().key) dn2 += Complex{1.0, 0.0};
      if (parts.size() > 1 and derivatives[k].key == parts.back().key) dn2 += Complex{0.0, 1.0};
      if (dn2 == 0.0) continue;
      R.derivatives[k].resize(f_grid.size());
      for (Size iv = 0; iv < f_grid.size(); iv++) {
        R.derivatives[k][iv] = fresnel_reflectance_derivative(n_in, n2[iv], angle, dn2);
      }
    }
    return R;
  };

  return specular_properties(reflectance, surf_point, za_inc_grid, aa_inc_grid, za_scat_grid, aa_scat_grid);
}

std::ostream& operator<<(std::ostream& os, const FresnelSurfaceScatterer& s) { return os << std::format("{}", s); }

void xml_io_stream<FresnelSurfaceScatterer>::write(std::ostream&                  os,
                                                   const FresnelSurfaceScatterer& x,
                                                   bofstream*                     pbofs,
                                                   std::string_view               name) {
  XMLTag tag(type_name, "name", name);
  tag.write_to_stream(os);

  // NaN if it is that of the ray
  xml_write_to_stream(os, x.n1.value_or(std::numeric_limits<Numeric>::quiet_NaN()), pbofs, "n1"sv);
  xml_write_to_stream(os, x.refractive_index, pbofs);
  xml_write_to_stream(os, x.refractive_index_imag, pbofs);

  tag.write_to_end_stream(os);
}

void xml_io_stream<FresnelSurfaceScatterer>::read(std::istream& is, FresnelSurfaceScatterer& x, bifstream* pbifs) {
  XMLTag tag;
  tag.read_from_stream(is);
  tag.check_name(type_name);

  Numeric n1{};
  xml_read_from_stream(is, n1, pbifs);
  x.n1 = std::isnan(n1) ? std::nullopt : std::optional{n1};
  xml_read_from_stream(is, x.refractive_index, pbifs);
  xml_read_from_stream(is, x.refractive_index_imag, pbifs);

  tag.read_from_stream(is);
  tag.check_end_name(type_name);
}
